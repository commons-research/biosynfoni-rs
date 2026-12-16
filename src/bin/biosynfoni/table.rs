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

/// Name of the SMILES column when none is chosen.
pub const DEFAULT_SMILES_COLUMN: &str = "smiles";

/// Where a table is read from and written to.
pub struct Table<'a> {
    pub input: &'a str,
    pub output: &'a str,
    /// Field delimiter of the input and the output.
    pub delimiter: u8,
    pub smiles_column: &'a str,
}

/// Writes `table.input` to `table.output` with the Substructure key counts of
/// `settings.version` appended to every row, in input order.
pub fn run(table: &Table<'_>, settings: &Settings) -> anyhow::Result<()> {
    let set = SubstructureSet::for_version(settings.version)?;
    let mut reader = ReaderBuilder::new()
        .delimiter(table.delimiter)
        .from_path(table.input)
        .with_context(|| format!("opening {}", table.input))?;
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

    let file = File::create(table.output).with_context(|| format!("creating {}", table.output))?;
    let mut writer = WriterBuilder::new()
        .delimiter(table.delimiter)
        .from_writer(file);
    let mut header_row = headers.clone();
    for key in set.keys() {
        header_row.push_field(key.id());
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
        write_chunk(&mut writer, &set, &chunk, smiles_index, done, settings)?;
        done += chunk.len();
        progress.set_position(done as u64);
    }
    progress.finish_and_clear();
    writer
        .flush()
        .with_context(|| format!("writing {}", table.output))?;
    if settings.verbose {
        eprintln!("wrote {done} rows to {}", table.output);
    }
    Ok(())
}

/// Fingerprints `chunk` (rows `first_row..`) and writes each row with its counts.
fn write_chunk<W: Write>(
    writer: &mut csv::Writer<W>,
    set: &SubstructureSet,
    chunk: &[StringRecord],
    smiles_index: usize,
    first_row: usize,
    settings: &Settings,
) -> anyhow::Result<()> {
    let smiles: Vec<&str> = chunk
        .iter()
        .map(|record| record.get(smiles_index).unwrap_or_default())
        .collect();
    let results = set.fingerprints(&smiles, settings.overlap);
    for (offset, (record, result)) in chunk.iter().zip(results).enumerate() {
        let mut row = record.clone();
        match result {
            Ok(fingerprint) => {
                for count in fingerprint {
                    row.push_field(&count.to_string());
                }
            }
            Err(_) => {
                log_invalid_smiles(first_row + offset, smiles[offset])?;
                for _ in 0..set.len() {
                    row.push_field("");
                }
            }
        }
        writer.write_record(&row)?;
    }
    Ok(())
}

/// Counts the data rows of `table.input` with the csv reader, so quoted
/// newlines count once.
fn count_rows(table: &Table<'_>) -> anyhow::Result<u64> {
    let mut reader = ReaderBuilder::new()
        .delimiter(table.delimiter)
        .from_path(table.input)
        .with_context(|| format!("opening {}", table.input))?;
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
