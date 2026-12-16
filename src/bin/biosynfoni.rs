//! Command-line interface mirroring the Python `biosynfoni` entry point.
//!
//! Only SMILES input is supported; `--repr sdf` and `--repr inchi` are rejected.

use std::fs::{self, OpenOptions};
use std::io::Write;
use std::process::ExitCode;

use anyhow::{Context, bail};
use biosynfoni_rs::{Molecule, OverlapAllowance, SubstructureSet, Version};
use clap::builder::PossibleValuesParser;
use clap::{Parser, ValueEnum};

#[derive(Debug, Clone, Copy, PartialEq, Eq, ValueEnum)]
enum Repr {
    Sdf,
    Smiles,
    Inchi,
}

impl Repr {
    /// Python's input type induction from the first input.
    fn induce(first: &str) -> Self {
        if first.ends_with(".sdf") {
            Self::Sdf
        } else if first.starts_with("InChI=") {
            Self::Inchi
        } else if !first.contains('.') {
            Self::Smiles
        } else {
            Self::Sdf
        }
    }

    const fn name(self) -> &'static str {
        match self {
            Self::Sdf => "sdf",
            Self::Smiles => "smiles",
            Self::Inchi => "inchi",
        }
    }
}

fn version_names() -> Vec<&'static str> {
    Version::ALL.iter().map(|version| version.name()).collect()
}

/// Biosynfoni count fingerprints of SMILES strings.
#[derive(Debug, Parser)]
#[command(name = "biosynfoni", version = None)]
struct Args {
    /// Molecule representation(s) to fingerprint: SMILES string(s).
    #[arg(required = true, value_name = "input: molecule(s)")]
    input: Vec<String>,

    /// Input type of the molecule(s); induced from the first input when omitted.
    #[arg(short = 'r', long = "repr", value_enum)]
    repr: Option<Repr>,

    /// Fingerprint version.
    #[arg(short = 'v', long = "version", value_parser = PossibleValuesParser::new(version_names()), default_value = Version::default().name())]
    version: String,

    /// Output file name; defaults to a dated name.
    #[arg(short = 'o', long = "output")]
    output: Option<String>,

    /// Block overlap between different substructures.
    #[arg(short = 'l', long = "intersub_block", visible_alias = "lessblocking")]
    intersub_block: bool,

    /// Block overlap between matches of the same substructure.
    #[arg(short = 'a', long = "intrasub_block", visible_alias = "intrasub")]
    intrasub_block: bool,

    /// Allow all overlap: between different and between same substructures.
    #[arg(short = 'n', long = "noblocking", visible_alias = "noblockingstrong")]
    noblocking: bool,

    /// Also write a file with coverage data.
    #[arg(short = 'c', long = "coverage")]
    coverage: bool,

    /// Print fingerprints to stdout instead of saving (default for a single molecule).
    #[arg(short = 'p', long = "nosave", visible_alias = "printonly")]
    nosave: bool,

    /// Print progress messages to stderr (default when saving).
    #[arg(short = 'V', long = "verbose")]
    verbose: bool,

    /// Save even for a single molecule.
    #[arg(short = 's', long = "save")]
    save: bool,
}

/// Python's `outfile_namer`: `MMDD_<root>` with the root's directory,
/// extension and a redundant date prefix stripped.
fn outfile_namer(root: &str) -> String {
    let date = chrono::Local::now().format("%m%d").to_string();
    let file = root.rsplit('/').next().unwrap_or(root);
    let stem = file.split('.').next().unwrap_or(file);
    format!("{date}_{}", stem.replace(&format!("{date}_"), ""))
}

/// Sibling file of the `.bsf` output, e.g. `_coverages.tsv`.
fn sibling(output: &str, suffix: &str) -> String {
    match output.strip_suffix(".bsf") {
        Some(stem) => format!("{stem}{suffix}"),
        None => format!("{output}{suffix}"),
    }
}

fn main() -> ExitCode {
    match run(Args::parse()) {
        Ok(()) => ExitCode::SUCCESS,
        Err(error) => {
            eprintln!("error: {error:#}");
            ExitCode::FAILURE
        }
    }
}

/// Options shared by every input mode, resolved from the command line.
struct Settings {
    version: Version,
    overlap: OverlapAllowance,
    /// Default-name tag of the `overlap`: `""`, `"_partialblock"` or `"_block"`.
    overlap_tag: &'static str,
    coverage: bool,
    /// Print Fingerprints to stdout instead of saving them.
    nosave: bool,
    verbose: bool,
}

impl Settings {
    /// Resolves the options for a run over `inputs` molecules, applying
    /// Python's save/print defaults: one molecule prints, several save.
    fn resolve(args: &Args, inputs: usize) -> anyhow::Result<Self> {
        let version: Version = args.version.parse()?;
        let (intersub_block, intrasub_block) = if args.noblocking {
            (false, false)
        } else {
            (args.intersub_block, args.intrasub_block)
        };
        let overlap = OverlapAllowance {
            intersub: !intersub_block,
            intrasub: !intrasub_block,
        };
        let overlap_tag = if intrasub_block {
            "_block"
        } else if intersub_block {
            "_partialblock"
        } else {
            ""
        };

        let mut nosave = args.nosave;
        let mut verbose = args.verbose.then_some(true);
        let save = if args.save {
            true
        } else if inputs == 1 {
            nosave = true;
            false
        } else {
            false
        };
        if nosave {
            verbose.get_or_insert(false);
        }
        if save {
            verbose.get_or_insert(true);
        }

        Ok(Self {
            version,
            overlap,
            overlap_tag,
            coverage: args.coverage,
            nosave,
            verbose: verbose.unwrap_or(false),
        })
    }

    /// Output file name: an explicit `-o` name keeps its extension or gets
    /// `suffix`; otherwise `MMDD_<root>_<version><overlap tag><suffix>`.
    fn output_name(&self, explicit: Option<&str>, root: &str, suffix: &str) -> String {
        match explicit {
            Some(name) if name.contains('.') => name.to_owned(),
            Some(name) => format!("{name}{suffix}"),
            None => format!(
                "{}{suffix}",
                outfile_namer(&format!("{root}_{}{}", self.version, self.overlap_tag))
            ),
        }
    }
}

fn run(args: Args) -> anyhow::Result<()> {
    let repr = args.repr.unwrap_or_else(|| Repr::induce(&args.input[0]));
    if repr != Repr::Smiles {
        bail!(
            "{} input is not supported, only SMILES (pass `-r smiles` for SMILES containing '.')",
            repr.name()
        );
    }
    let settings = Settings::resolve(&args, args.input.len())?;
    let output = settings.output_name(args.output.as_deref(), &format!("{}s", repr.name()), ".bsf");
    run_positional(&args.input, &output, &settings)
}

/// The positional SMILES pipeline: Fingerprints for `input`, printed or saved
/// next to `output`.
fn run_positional(input: &[String], output: &str, settings: &Settings) -> anyhow::Result<()> {
    let Settings {
        version,
        overlap,
        coverage: with_coverage,
        nosave,
        verbose,
        ..
    } = *settings;
    let set = SubstructureSet::for_version(version)?;

    if verbose {
        eprintln!("looping over {} molecules...", input.len());
    }
    let mut fingerprints = Vec::with_capacity(input.len());
    let mut coverages = Vec::new();
    for (index, smiles) in input.iter().enumerate() {
        let Ok(molecule) = smiles.parse::<Molecule>() else {
            let mut errors = OpenOptions::new()
                .create(true)
                .append(true)
                .open("biosynfoni.err")
                .context("opening biosynfoni.err")?;
            writeln!(errors, "{index}\t{smiles}").context("writing biosynfoni.err")?;
            fingerprints.push(None);
            coverages.push(None);
            continue;
        };
        if overlap == OverlapAllowance::ALL && !with_coverage {
            fingerprints.push(Some(set.fingerprint(&molecule)));
        } else {
            let result = set.biosynfoni(&molecule, overlap);
            coverages.push(Some(result.coverage()));
            fingerprints.push(Some(result.fingerprint()));
        }
    }

    let rows: Vec<String> = fingerprints
        .iter()
        .map(|fp| match fp {
            Some(fp) => fp
                .iter()
                .map(usize::to_string)
                .collect::<Vec<_>>()
                .join(","),
            None => "None".to_owned(),
        })
        .collect();
    let coverage_lines: Vec<String> = coverages
        .iter()
        .map(|c| c.map_or_else(|| "None".to_owned(), |c| format!("{c:?}")))
        .collect();

    if nosave {
        let mut stdout = std::io::stdout().lock();
        for row in &rows {
            writeln!(stdout, "{row}")?;
        }
        if verbose && with_coverage {
            eprintln!("coverages:\n{}", coverage_lines.join("\n"));
        }
        return Ok(());
    }

    if with_coverage {
        let path = sibling(output, "_coverages.tsv");
        if verbose {
            eprintln!("writing coverages to {path}...");
        }
        fs::write(&path, coverage_lines.join("\n") + "\n")
            .with_context(|| format!("writing {path}"))?;
    }
    if verbose {
        eprintln!("writing {} biosynfonies to {output}...", rows.len());
    }
    fs::write(output, rows.join("\n") + "\n").with_context(|| format!("writing {output}"))?;
    let inputs = sibling(output, "_input.tsv");
    fs::write(&inputs, input.join("\n")).with_context(|| format!("writing {inputs}"))?;

    let smarts_path = format!("{}.smarts", outfile_namer(&format!("version_{version}")));
    let smarts: String = set
        .keys()
        .iter()
        .map(|key| format!("{}\t{}\n", key.id(), key.smarts()))
        .collect();
    fs::write(&smarts_path, smarts).with_context(|| format!("writing {smarts_path}"))?;

    if verbose {
        eprintln!("done");
    }
    Ok(())
}
