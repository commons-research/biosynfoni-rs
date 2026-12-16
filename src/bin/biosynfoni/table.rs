//! Table input: a delimited file with a header and a SMILES column, written
//! back with one count column per Substructure key appended.

use std::fs::File;
use std::io::Write;

use anyhow::{Context, bail};
use biosynfoni_rs::SubstructureSet;
use csv::{ReaderBuilder, StringRecord, WriterBuilder};
use indicatif::{ProgressBar, ProgressDrawTarget, ProgressStyle};

use super::{Settings, log_invalid_smiles};

/// Rows fingerprinted and written per batch, which bounds memory use.
const CHUNK_ROWS: usize = 10_000;

/// Header of the Coverage column that `-c` appends after the key columns.
const COVERAGE_COLUMN: &str = "coverage";

/// Name of the SMILES column when none is chosen.
pub const DEFAULT_SMILES_COLUMN: &str = "smiles";

/// Where a table is read from and written to.
pub struct Table<'a> {
    pub input: &'a str,
    /// Output file, or `None` for stdout.
    pub output: Option<&'a str>,
    pub input_delimiter: u8,
    pub output_delimiter: u8,
    pub smiles_column: &'a str,
}

/// Writes `table.input` to `table.output` with the Substructure key counts of
/// `settings.version` appended to every row, in input order.
pub fn run(table: &Table<'_>, settings: &Settings) -> anyhow::Result<()> {
    let set = SubstructureSet::for_version(settings.version)?;
    let mut reader = open_reader(table)?;
    let headers = reader
        .headers()
        .with_context(|| format!("reading the header of {}", table.input))?
        .clone();
    let smiles_index = headers
        .iter()
        .position(|header| header == table.smiles_column)
        .with_context(|| {
            format!(
                "no `{}` column in {}; available columns: {}",
                table.smiles_column,
                table.input,
                headers.iter().collect::<Vec<_>>().join(", ")
            )
        })?;
    for key in set.keys() {
        if headers.iter().any(|header| header == key.id()) {
            bail!(
                "{} already has a column named like the Substructure key `{}`",
                table.input,
                key.id()
            );
        }
    }

    if settings.coverage && headers.iter().any(|header| header == COVERAGE_COLUMN) {
        bail!(
            "{} already has a column named `{COVERAGE_COLUMN}`, which -c would add",
            table.input
        );
    }

    let (sink, destination): (Box<dyn Write>, &str) = match table.output {
        Some(path) => (
            Box::new(File::create(path).with_context(|| format!("creating {path}"))?),
            path,
        ),
        None => (Box::new(std::io::stdout().lock()), "stdout"),
    };
    let mut writer = WriterBuilder::new()
        .delimiter(table.output_delimiter)
        .from_writer(sink);
    let mut header_row = headers.clone();
    for key in set.keys() {
        header_row.push_field(key.id());
    }
    if settings.coverage {
        header_row.push_field(COVERAGE_COLUMN);
    }
    writer.write_record(&header_row)?;

    let progress = if settings.verbose {
        eprintln!("fingerprinting {}...", table.input);
        let total = count_rows(table)?;
        let bar = ProgressBar::with_draw_target(Some(total), ProgressDrawTarget::stderr());
        bar.set_style(
            ProgressStyle::with_template("{bar:40} {pos}/{len} rows {per_sec} ETA {eta}")
                .expect("the progress template is valid"),
        );
        bar
    } else {
        ProgressBar::hidden()
    };
    let run = Run {
        set: &set,
        smiles_index,
        settings,
    };
    let mut records = reader.into_records();
    let mut chunk: Vec<StringRecord> = Vec::with_capacity(CHUNK_ROWS);
    let mut done = 0;
    loop {
        chunk.clear();
        for record in records.by_ref().take(CHUNK_ROWS) {
            chunk.push(record.with_context(|| format!("reading {}", table.input))?);
        }
        if chunk.is_empty() {
            break;
        }
        write_chunk(&mut writer, &run, &chunk, done)?;
        done += chunk.len();
        progress.set_position(done as u64);
    }
    progress.finish_and_clear();
    writer
        .flush()
        .with_context(|| format!("writing {destination}"))?;
    if settings.verbose {
        eprintln!("wrote {done} rows to {destination}");
    }
    Ok(())
}

/// What stays fixed while a table's chunks are fingerprinted.
struct Run<'a> {
    set: &'a SubstructureSet,
    smiles_index: usize,
    settings: &'a Settings,
}

/// Fingerprints `chunk` (rows `first_row..`) and writes each row with its counts.
fn write_chunk<W: Write>(
    writer: &mut csv::Writer<W>,
    run: &Run<'_>,
    chunk: &[StringRecord],
    first_row: usize,
) -> anyhow::Result<()> {
    let Run {
        set,
        smiles_index,
        settings,
    } = *run;
    let smiles: Vec<&str> = chunk
        .iter()
        .map(|record| {
            record
                .get(smiles_index)
                .expect("the csv reader rejects rows shorter than the header")
        })
        .collect();
    let results: Vec<_> = if settings.coverage {
        set.fingerprints_with_coverage(&smiles, settings.overlap, settings.normalisation)
            .into_iter()
            .map(|result| result.map(|(fingerprint, coverage)| (fingerprint, Some(coverage))))
            .collect()
    } else {
        set.fingerprints(&smiles, settings.overlap, settings.normalisation)
            .into_iter()
            .map(|result| result.map(|fingerprint| (fingerprint, None)))
            .collect()
    };
    for (offset, (record, result)) in chunk.iter().zip(results).enumerate() {
        let mut row = record.clone();
        match result {
            Ok((fingerprint, coverage)) => {
                for count in fingerprint {
                    row.push_field(&count.to_string());
                }
                if let Some(coverage) = coverage {
                    row.push_field(&format!("{coverage:?}"));
                }
            }
            Err(_) => {
                log_invalid_smiles(first_row + offset, smiles[offset])?;
                let columns = set.len() + usize::from(settings.coverage);
                for _ in 0..columns {
                    row.push_field("");
                }
            }
        }
        writer.write_record(&row)?;
    }
    Ok(())
}

/// Opens `table.input` with its delimiter.
fn open_reader(table: &Table<'_>) -> anyhow::Result<csv::Reader<File>> {
    ReaderBuilder::new()
        .delimiter(table.input_delimiter)
        .from_path(table.input)
        .with_context(|| format!("opening {}", table.input))
}

/// Counts the data rows of `table.input` with the csv reader, so quoted
/// newlines count once.
fn count_rows(table: &Table<'_>) -> anyhow::Result<u64> {
    let mut reader = open_reader(table)?;
    let mut record = csv::ByteRecord::new();
    let mut rows = 0;
    while reader
        .read_byte_record(&mut record)
        .with_context(|| format!("reading {}", table.input))?
    {
        rows += 1;
    }
    Ok(rows)
}
