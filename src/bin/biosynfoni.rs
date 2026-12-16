//! Command-line interface mirroring the Python `biosynfoni` entry point.
//!
//! SMILES strings and CSV tables are supported; `--repr sdf` and `--repr inchi`
//! are rejected.

#[path = "biosynfoni/table.rs"]
mod table;

use std::fs::{self, OpenOptions};
use std::io::Write;
use std::path::Path;
use std::process::ExitCode;

use anyhow::{Context, bail};
use biosynfoni_rs::{Molecule, OverlapAllowance, SubstructureSet, TautomerNormalisation, Version};
use clap::builder::PossibleValuesParser;
use clap::{Parser, ValueEnum};

#[derive(Debug, Clone, Copy, PartialEq, Eq, ValueEnum)]
enum Repr {
    Sdf,
    Smiles,
    Inchi,
    /// A delimited table; `.tsv` selects tabs, anything else commas.
    #[value(name = "csv")]
    Table,
}

impl Repr {
    /// Python's input type induction from the first input.
    fn induce(first: &str) -> Self {
        if table_delimiter(first).is_some() {
            Self::Table
        } else if first.ends_with(".sdf") {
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
            Self::Table => "csv",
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
    /// Molecule representation(s) to fingerprint: SMILES string(s) or one CSV table path.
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

    /// Keep each molecule's tautomer as written instead of converting it to its
    /// canonical tautomer (reproduces the reference implementation).
    #[arg(long = "no-tautomer-normalisation")]
    no_tautomer_normalisation: bool,

    /// Table input: name of the SMILES column.
    #[arg(long = "smiles-column", default_value = table::DEFAULT_SMILES_COLUMN)]
    smiles_column: String,

    /// Save even for a single molecule.
    #[arg(short = 's', long = "save")]
    save: bool,

    /// Number of worker threads (default: rayon's, honouring RAYON_NUM_THREADS).
    #[arg(short = 'j', long = "threads", value_name = "N")]
    threads: Option<usize>,
}

/// Python's `outfile_namer`: `MMDD_<root>` with the root's directory and a
/// redundant date prefix stripped. `root` carries no extension.
fn outfile_namer(root: &str) -> String {
    let date = chrono::Local::now().format("%m%d").to_string();
    let stem = root.rsplit('/').next().unwrap_or(root);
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
    normalisation: TautomerNormalisation,
    /// Print Fingerprints to stdout instead of saving them.
    nosave: bool,
    verbose: bool,
}

/// What the positional inputs are, which sets the save/print defaults.
#[derive(Clone, Copy)]
enum Inputs {
    /// This many SMILES strings.
    Molecules(usize),
    /// One table, always saved unless `-p`.
    Table,
}

impl Settings {
    /// Resolves the options for `inputs`, applying Python's save/print
    /// defaults: one molecule prints, several save. A table saves, and shows
    /// progress whenever it saves or `-V` is given.
    fn resolve(args: &Args, inputs: Inputs) -> anyhow::Result<Self> {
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

        let (nosave, verbose) = match inputs {
            Inputs::Table => (args.nosave, args.verbose || !args.nosave),
            Inputs::Molecules(count) => {
                let mut nosave = args.nosave;
                let mut verbose = args.verbose.then_some(true);
                let save = if args.save {
                    true
                } else if count == 1 {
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
                (nosave, verbose.unwrap_or(false))
            }
        };

        Ok(Self {
            version,
            overlap,
            overlap_tag,
            coverage: args.coverage,
            normalisation: if args.no_tautomer_normalisation {
                TautomerNormalisation::Off
            } else {
                TautomerNormalisation::Canonical
            },
            nosave,
            verbose,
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
    if let Some(threads) = args.threads {
        rayon::ThreadPoolBuilder::new()
            .num_threads(threads)
            .build_global()
            .context("configuring the thread pool")?;
    }
    let repr = args.repr.unwrap_or_else(|| Repr::induce(&args.input[0]));
    match repr {
        Repr::Smiles => {}
        Repr::Table => return run_table(&args),
        Repr::Sdf | Repr::Inchi => bail!(
            "{} input is not supported, only SMILES and CSV tables (pass `-r smiles` for SMILES containing '.')",
            repr.name()
        ),
    }
    if let Some(path) = args
        .input
        .iter()
        .find(|input| table_delimiter(input).is_some())
    {
        bail!("`{path}` looks like a table; pass it as the only input");
    }
    let settings = Settings::resolve(&args, Inputs::Molecules(args.input.len()))?;
    let output = settings.output_name(args.output.as_deref(), &format!("{}s", repr.name()), ".bsf");
    run_positional(&args.input, &output, &settings)
}

/// The table pipeline: `args.input[0]` is written with Substructure key counts.
fn run_table(args: &Args) -> anyhow::Result<()> {
    let [input] = args.input.as_slice() else {
        bail!(
            "table input takes exactly one path, got {}",
            args.input.len()
        );
    };
    let settings = Settings::resolve(args, Inputs::Table)?;
    let path = Path::new(input);
    let stem = path
        .file_stem()
        .and_then(|stem| stem.to_str())
        .unwrap_or(input);
    // A path without a table suffix (`-r csv`) is read as commas and saved as `.csv`.
    let (input_delimiter, suffix) = match table_delimiter(input) {
        Some(delimiter) => (
            delimiter,
            format!(
                ".{}",
                path.extension().and_then(|e| e.to_str()).unwrap_or("")
            ),
        ),
        None => (b',', ".csv".to_owned()),
    };
    let explicit_output = args
        .output
        .as_deref()
        .map(|name| {
            table_delimiter(name)
                .map(|delimiter| (name, delimiter))
                .with_context(|| format!("output `{name}` must end in .csv or .tsv"))
        })
        .transpose()?;
    let (output, output_delimiter) = match (explicit_output, settings.nosave) {
        (_, true) => (None, input_delimiter),
        (Some((name, delimiter)), false) => (Some(name.to_owned()), delimiter),
        (None, false) => (
            Some(settings.output_name(None, stem, &suffix)),
            input_delimiter,
        ),
    };
    table::run(
        &table::Table {
            input,
            output: output.as_deref(),
            input_delimiter,
            output_delimiter,
            smiles_column: &args.smiles_column,
        },
        &settings,
    )
}

/// Field delimiter of a path ending in `.csv` or `.tsv`, in any letter case.
fn table_delimiter(path: &str) -> Option<u8> {
    let extension = Path::new(path).extension()?.to_str()?;
    if extension.eq_ignore_ascii_case("csv") {
        Some(b',')
    } else if extension.eq_ignore_ascii_case("tsv") {
        Some(b'\t')
    } else {
        None
    }
}

/// Appends `<row index>\t<SMILES>` to `biosynfoni.err`.
fn log_invalid_smiles(index: usize, smiles: &str) -> anyhow::Result<()> {
    let mut errors = OpenOptions::new()
        .create(true)
        .append(true)
        .open("biosynfoni.err")
        .context("opening biosynfoni.err")?;
    writeln!(errors, "{index}\t{smiles}").context("writing biosynfoni.err")
}

/// The positional SMILES pipeline: Fingerprints for `input`, printed or saved
/// next to `output`.
fn run_positional(input: &[String], output: &str, settings: &Settings) -> anyhow::Result<()> {
    let Settings {
        version,
        overlap,
        coverage: with_coverage,
        normalisation,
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
    let mut failed = 0;
    for (index, smiles) in input.iter().enumerate() {
        let Ok(molecule) = Molecule::parse(smiles, normalisation) else {
            eprintln!("invalid SMILES at {index}: {smiles}");
            failed += 1;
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
    if failed > 0 {
        eprintln!("{failed} of {} molecules failed to parse", input.len());
        if failed == input.len() {
            bail!("no molecule parsed");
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

    if verbose {
        eprintln!("done");
    }
    Ok(())
}
