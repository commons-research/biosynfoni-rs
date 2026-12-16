//! Table input: a delimited file with a header and a SMILES column, written
//! back with one count column per Substructure key appended.

use std::fs::File;
use std::io::Write;

use anyhow::{Context, bail};
use biosynfoni_rs::SubstructureSet;
use csv::{ReaderBuilder, StringRecord, WriterBuilder};

use super::{Settings, log_invalid_smiles};

/// Rows fingerprinted and written per batch, which bounds memory use.
const CHUNK_ROWS: usize = 10_000;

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
    let mut reader = ReaderBuilder::new()
        .delimiter(table.input_delimiter)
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
    writer.write_record(&header_row)?;

    if settings.verbose {
        eprintln!("fingerprinting {}...", table.input);
    }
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
    }
    writer
        .flush()
        .with_context(|| format!("writing {destination}"))?;
    if settings.verbose {
        eprintln!("wrote {done} rows to {destination}");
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
