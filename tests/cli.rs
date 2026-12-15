//! End-to-end checks of the `biosynfoni` binary.

use std::fs;
use std::path::{Path, PathBuf};
use std::process::{Command, Output};

const SMILES: [&str; 2] = ["CC(=O)CC=O", "C1CCCCC1"];

fn biosynfoni(dir: &Path, args: &[&str]) -> Output {
    Command::new(env!("CARGO_BIN_EXE_biosynfoni"))
        .current_dir(dir)
        .args(args)
        .output()
        .unwrap()
}

fn scratch_dir(name: &str) -> PathBuf {
    let dir = std::env::temp_dir().join(format!("biosynfoni-cli-{name}-{}", std::process::id()));
    let _ = fs::remove_dir_all(&dir);
    fs::create_dir_all(&dir).unwrap();
    dir
}

fn row(smiles: &str) -> String {
    let fp = biosynfoni_rs::fingerprint(smiles).unwrap();
    fp.iter()
        .map(usize::to_string)
        .collect::<Vec<_>>()
        .join(",")
}

#[test]
fn single_smiles_prints_fingerprint() {
    let dir = scratch_dir("single");
    let out = biosynfoni(&dir, &[SMILES[0]]);
    assert!(out.status.success());
    assert_eq!(
        String::from_utf8(out.stdout).unwrap(),
        row(SMILES[0]) + "\n"
    );
    assert_eq!(
        fs::read_dir(&dir).unwrap().count(),
        0,
        "printing must not save"
    );
}

#[test]
fn invalid_smiles_prints_none_and_logs_error() {
    let dir = scratch_dir("invalid");
    let out = biosynfoni(&dir, &["-p", SMILES[0], "C(("]);
    assert!(out.status.success());
    assert_eq!(
        String::from_utf8(out.stdout).unwrap(),
        format!("{}\nNone\n", row(SMILES[0]))
    );
    assert_eq!(
        fs::read_to_string(dir.join("biosynfoni.err")).unwrap(),
        "1\tC((\n"
    );
}

#[test]
fn multiple_smiles_save_fingerprints_coverage_inputs_and_version() {
    let dir = scratch_dir("save");
    let out = biosynfoni(&dir, &["-c", "-o", "fps", SMILES[0], SMILES[1]]);
    assert!(
        out.status.success(),
        "{}",
        String::from_utf8_lossy(&out.stderr)
    );
    assert_eq!(
        fs::read_to_string(dir.join("fps.bsf")).unwrap(),
        format!("{}\n{}\n", row(SMILES[0]), row(SMILES[1]))
    );
    assert_eq!(
        fs::read_to_string(dir.join("fps_coverages.tsv")).unwrap(),
        "1.0\n1.0\n"
    );
    assert_eq!(
        fs::read_to_string(dir.join("fps_input.tsv")).unwrap(),
        SMILES.join("\n")
    );
    let smarts = fs::read_dir(&dir)
        .unwrap()
        .map(|e| e.unwrap().file_name().into_string().unwrap())
        .find(|name| name.ends_with("_version_full_1103.smarts"))
        .expect("version SMARTS file");
    assert_eq!(
        fs::read_to_string(dir.join(smarts))
            .unwrap()
            .lines()
            .count(),
        39
    );
}

#[test]
fn rejects_non_smiles_input() {
    let dir = scratch_dir("inchi");
    let out = biosynfoni(&dir, &["InChI=1S/CH4/h1H4"]);
    assert!(!out.status.success());
}
