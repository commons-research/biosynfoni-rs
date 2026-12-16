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
fn invalid_smiles_prints_none_and_reports_on_stderr() {
    let dir = scratch_dir("invalid");
    let out = biosynfoni(&dir, &["-p", SMILES[0], "C(("]);
    assert!(out.status.success());
    assert_eq!(
        String::from_utf8(out.stdout).unwrap(),
        format!("{}\nNone\n", row(SMILES[0]))
    );
    assert_eq!(
        String::from_utf8(out.stderr).unwrap(),
        "invalid SMILES at 1: C((\n1 of 2 molecules failed to parse\n"
    );
    assert_eq!(fs::read_dir(&dir).unwrap().count(), 0, "no error file");
}

#[test]
fn all_smiles_invalid_fails() {
    let dir = scratch_dir("all-invalid");
    let out = biosynfoni(&dir, &["-o", "fps", "C((", "biosynfoni"]);
    assert!(!out.status.success());
    assert!(String::from_utf8_lossy(&out.stderr).contains("2 of 2 molecules failed to parse"));
    assert_eq!(fs::read_dir(&dir).unwrap().count(), 0, "nothing saved");
}

#[test]
fn table_path_among_smiles_is_rejected() {
    let dir = scratch_dir("mixed");
    let out = biosynfoni(&dir, &["biosynfoni", "molecules.csv"]);
    assert!(!out.status.success());
    assert!(
        String::from_utf8_lossy(&out.stderr)
            .contains("`molecules.csv` looks like a table; pass it as the only input")
    );
}

#[test]
fn multiple_smiles_save_only_fingerprints_and_coverage() {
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
        fs::read_dir(&dir).unwrap().count(),
        2,
        "only .bsf and coverages"
    );
}

#[test]
fn rejects_non_smiles_input() {
    let dir = scratch_dir("inchi");
    let out = biosynfoni(&dir, &["InChI=1S/CH4/h1H4"]);
    assert!(!out.status.success());
}

const KEY_IDS: &str = "co_coa,co_nadh,co_nadph,allstnd_aminos,nonstnd_aminos,s_openpyr_C6O6,s_openfur_C5O5,s_pyranose_C5O4,s_furanose_C4O3,d_indoleC2N_12,d_phenylC2N_9,d_c5n_6,d_c4n_5,d_phenylC3_9_strict,d_phenylC2_8_strict,d_phenylC1_7_strict,d_isoprene_5,d2_acetyl_C2O1,d2_methylmalonyl_C3,d_ethyl_2,d_methyl_1,phosphate_2,sulfonate_2,hal_f,hal_cl,hal_br,hal_i,n_nitrate_1,o_epoxy_1,o_ether_1,o_hydroxyl_1,r_c3,r_c4,r_c5,r_c6,r_c7,r_c8,r_c9,r_c10";
/// Counts of `CC(=O)CC=O` under `full_1103` with all Overlap allowed.
const KETO_ALDEHYDE_COUNTS: &str =
    "0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,3,1,3,1,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0";
/// Counts of `C1CCCCC1` under `full_1103` with all Overlap allowed.
const CYCLOHEXANE_COUNTS: &str =
    "0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,6,0,0,0,0,0,0,0,0,0,0,0,0,0,0,1,0,0,0,0";
const EMPTY_COUNTS: &str = ",,,,,,,,,,,,,,,,,,,,,,,,,,,,,,,,,,,,,,";

fn files(dir: &Path) -> Vec<String> {
    let mut names: Vec<String> = fs::read_dir(dir)
        .unwrap()
        .map(|e| e.unwrap().file_name().into_string().unwrap())
        .collect();
    names.sort();
    names
}

#[test]
fn csv_in_csv_out_appends_key_columns_and_writes_nothing_else() {
    let dir = scratch_dir("csv-basic");
    fs::write(
        dir.join("in.csv"),
        "id,smiles,name\n1,CC(=O)CC=O,\"a, b\"\n2,C1CCCCC1,c\n",
    )
    .unwrap();
    let out = biosynfoni(&dir, &["-o", "out.csv", "in.csv"]);
    assert!(
        out.status.success(),
        "{}",
        String::from_utf8_lossy(&out.stderr)
    );
    assert_eq!(
        fs::read_to_string(dir.join("out.csv")).unwrap(),
        format!(
            "id,smiles,name,{KEY_IDS}\n1,CC(=O)CC=O,\"a, b\",{KETO_ALDEHYDE_COUNTS}\n2,C1CCCCC1,c,{CYCLOHEXANE_COUNTS}\n"
        )
    );
    assert_eq!(files(&dir), ["in.csv", "out.csv"]);
}

#[test]
fn csv_output_keeps_row_order_across_chunk_boundaries() {
    let dir = scratch_dir("csv-chunks");
    let mut input = String::from("id,smiles\n");
    let mut expected = format!("id,smiles,{KEY_IDS}\n");
    for i in 0..10_003 {
        let (smiles, counts) = if i % 3 == 0 {
            ("CC(=O)CC=O", KETO_ALDEHYDE_COUNTS)
        } else {
            ("C1CCCCC1", CYCLOHEXANE_COUNTS)
        };
        input.push_str(&format!("{i},{smiles}\n"));
        expected.push_str(&format!("{i},{smiles},{counts}\n"));
    }
    fs::write(dir.join("in.csv"), input).unwrap();
    let out = biosynfoni(&dir, &["-o", "out.csv", "in.csv"]);
    assert!(out.status.success());
    assert!(fs::read_to_string(dir.join("out.csv")).unwrap() == expected);
}

#[test]
fn csv_version_and_overlap_flags_change_columns_and_counts() {
    let dir = scratch_dir("csv-flags");
    fs::write(dir.join("in.csv"), "smiles\nC1CCCCC1\n").unwrap();
    let blocked = biosynfoni(&dir, &["-l", "-a", "-o", "blocked.csv", "in.csv"]);
    assert!(blocked.status.success());
    let allowed = biosynfoni(&dir, &["-n", "-o", "allowed.csv", "in.csv"]);
    assert!(allowed.status.success());
    let blocked = fs::read_to_string(dir.join("blocked.csv")).unwrap();
    let allowed = fs::read_to_string(dir.join("allowed.csv")).unwrap();
    assert_eq!(
        blocked.lines().nth(1).unwrap(),
        "C1CCCCC1,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,3,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0"
    );
    assert_eq!(
        allowed.lines().nth(1).unwrap(),
        format!("C1CCCCC1,{CYCLOHEXANE_COUNTS}")
    );

    let regular = biosynfoni(&dir, &["-v", "regular_1008", "-o", "regular.csv", "in.csv"]);
    assert!(regular.status.success());
    let regular = fs::read_to_string(dir.join("regular.csv")).unwrap();
    assert_eq!(regular.lines().next().unwrap().split(',').count(), 1 + 29);
}

#[test]
fn csv_invalid_row_has_empty_cells_and_is_logged() {
    let dir = scratch_dir("csv-invalid");
    fs::write(dir.join("in.csv"), "id,smiles\n1,C1CCCCC1\n2,C((\n").unwrap();
    let out = biosynfoni(&dir, &["-o", "out.csv", "in.csv"]);
    assert!(out.status.success());
    assert_eq!(
        fs::read_to_string(dir.join("out.csv")).unwrap(),
        format!("id,smiles,{KEY_IDS}\n1,C1CCCCC1,{CYCLOHEXANE_COUNTS}\n2,C((,{EMPTY_COUNTS}\n")
    );
    assert_eq!(
        fs::read_to_string(dir.join("biosynfoni.err")).unwrap(),
        "1\tC((\n"
    );
}

#[test]
fn csv_default_output_name_is_dated_with_stem_version_and_suffix() {
    let dir = scratch_dir("csv-default-name");
    fs::write(dir.join("mols.csv"), "smiles\nC1CCCCC1\n").unwrap();
    let out = biosynfoni(&dir, &["-l", "mols.csv"]);
    assert!(out.status.success());
    let names = files(&dir);
    assert_eq!(names.len(), 2, "{names:?}");
    let output = names.iter().find(|n| *n != "mols.csv").unwrap();
    let (date, rest) = output.split_at(4);
    assert!(date.bytes().all(|b| b.is_ascii_digit()), "{output}");
    assert_eq!(rest, "_mols_full_1103_partialblock.csv");
}

#[test]
fn csv_repr_flag_forces_table_input() {
    let dir = scratch_dir("csv-repr");
    fs::write(dir.join("mols.txt"), "smiles\nC1CCCCC1\n").unwrap();
    let out = biosynfoni(&dir, &["-r", "csv", "-o", "out.csv", "mols.txt"]);
    assert!(
        out.status.success(),
        "{}",
        String::from_utf8_lossy(&out.stderr)
    );
    assert!(dir.join("out.csv").exists());
}

#[test]
fn csv_requires_exactly_one_path_and_a_smiles_column() {
    let dir = scratch_dir("csv-errors");
    fs::write(dir.join("a.csv"), "id,structure\n1,C1CCCCC1\n").unwrap();
    let missing = biosynfoni(&dir, &["a.csv"]);
    assert!(!missing.status.success());
    assert!(
        String::from_utf8_lossy(&missing.stderr).contains("id, structure"),
        "{}",
        String::from_utf8_lossy(&missing.stderr)
    );
    let two = biosynfoni(&dir, &["a.csv", "a.csv"]);
    assert!(!two.status.success());
}

#[test]
fn csv_smiles_column_selects_a_named_column() {
    let dir = scratch_dir("csv-column");
    fs::write(
        dir.join("a.csv"),
        "smiles,structure
not a molecule,C1CCCCC1
",
    )
    .unwrap();
    let out = biosynfoni(
        &dir,
        &["--smiles-column", "structure", "-o", "out.csv", "a.csv"],
    );
    assert!(
        out.status.success(),
        "{}",
        String::from_utf8_lossy(&out.stderr)
    );
    assert_eq!(
        fs::read_to_string(dir.join("out.csv")).unwrap(),
        format!("smiles,structure,{KEY_IDS}\nnot a molecule,C1CCCCC1,{CYCLOHEXANE_COUNTS}\n")
    );
}

#[test]
fn csv_header_equal_to_a_key_id_fails_before_writing() {
    let dir = scratch_dir("csv-collision");
    fs::write(dir.join("a.csv"), "smiles,hal_cl\nC1CCCCC1,1\n").unwrap();
    let out = biosynfoni(&dir, &["-o", "out.csv", "a.csv"]);
    assert!(!out.status.success());
    assert!(String::from_utf8_lossy(&out.stderr).contains("hal_cl"));
    assert_eq!(files(&dir), ["a.csv"]);
}

#[test]
fn tsv_input_converts_to_csv_output() {
    let dir = scratch_dir("tsv-to-csv");
    fs::write(dir.join("in.tsv"), "id\tsmiles\n1\tC1CCCCC1\n").unwrap();
    let out = biosynfoni(&dir, &["-o", "out.csv", "in.tsv"]);
    assert!(
        out.status.success(),
        "{}",
        String::from_utf8_lossy(&out.stderr)
    );
    assert_eq!(
        fs::read_to_string(dir.join("out.csv")).unwrap(),
        format!("id,smiles,{KEY_IDS}\n1,C1CCCCC1,{CYCLOHEXANE_COUNTS}\n")
    );
}

#[test]
fn tsv_default_output_keeps_the_tsv_suffix() {
    let dir = scratch_dir("tsv-default");
    fs::write(dir.join("mols.tsv"), "smiles\nC1CCCCC1\n").unwrap();
    assert!(biosynfoni(&dir, &["mols.tsv"]).status.success());
    assert!(
        files(&dir)
            .iter()
            .any(|n| n.ends_with("_mols_full_1103.tsv"))
    );
}

#[test]
fn csv_output_needs_a_csv_or_tsv_suffix() {
    let dir = scratch_dir("csv-bad-output");
    fs::write(dir.join("a.csv"), "smiles\nC1CCCCC1\n").unwrap();
    for name in ["out.txt", "out"] {
        let out = biosynfoni(&dir, &["-o", name, "a.csv"]);
        assert!(!out.status.success(), "{name}");
    }
    assert_eq!(files(&dir), ["a.csv"]);
}

#[test]
fn csv_nosave_prints_the_table_with_the_input_delimiter_and_writes_nothing() {
    let dir = scratch_dir("csv-print");
    fs::write(dir.join("in.tsv"), "smiles\nC1CCCCC1\n").unwrap();
    let out = biosynfoni(&dir, &["-p", "in.tsv"]);
    assert!(
        out.status.success(),
        "{}",
        String::from_utf8_lossy(&out.stderr)
    );
    assert_eq!(
        String::from_utf8_lossy(&out.stdout),
        format!(
            "smiles\t{}\nC1CCCCC1\t{}\n",
            KEY_IDS.replace(',', "\t"),
            CYCLOHEXANE_COUNTS.replace(',', "\t")
        )
    );
    assert_eq!(files(&dir), ["in.tsv"]);
}

#[test]
fn csv_coverage_flag_appends_coverage_column_without_side_file() {
    let dir = scratch_dir("csv-coverage");
    fs::write(dir.join("in.csv"), "id,smiles\n1,CC(=O)CC=O\n2,C((\n").unwrap();
    let out = biosynfoni(&dir, &["-c", "-o", "out.csv", "in.csv"]);
    assert!(
        out.status.success(),
        "{}",
        String::from_utf8_lossy(&out.stderr)
    );
    assert_eq!(
        fs::read_to_string(dir.join("out.csv")).unwrap(),
        format!(
            "id,smiles,{KEY_IDS},coverage\n1,CC(=O)CC=O,{KETO_ALDEHYDE_COUNTS},1.0\n2,C((,{EMPTY_COUNTS},\n"
        )
    );
    assert!(!files(&dir).iter().any(|n| n.contains("coverages")));
}

#[test]
fn csv_coverage_flag_rejects_input_coverage_header() {
    let dir = scratch_dir("csv-coverage-header");
    fs::write(dir.join("in.csv"), "smiles,coverage\nC1CCCCC1,x\n").unwrap();
    let out = biosynfoni(&dir, &["-c", "-o", "out.csv", "in.csv"]);
    assert!(!out.status.success());
    assert_eq!(files(&dir), ["in.csv"]);
}

#[test]
fn csv_single_thread_output_matches_default_threads() {
    let dir = scratch_dir("csv-threads");
    fs::write(
        dir.join("in.csv"),
        "smiles\nCC(=O)CC=O\nC1CCCCC1\nnot smiles\n",
    )
    .unwrap();
    let expected = format!(
        "smiles,{KEY_IDS}\nCC(=O)CC=O,{KETO_ALDEHYDE_COUNTS}\nC1CCCCC1,{CYCLOHEXANE_COUNTS}\nnot smiles,{EMPTY_COUNTS}\n"
    );
    for (name, extra) in [("one.csv", &["-j", "1"][..]), ("default.csv", &[][..])] {
        let mut args = vec!["-o", name];
        args.extend_from_slice(extra);
        args.push("in.csv");
        let out = biosynfoni(&dir, &args);
        assert!(
            out.status.success(),
            "{}",
            String::from_utf8_lossy(&out.stderr)
        );
        assert_eq!(
            fs::read_to_string(dir.join(name)).unwrap(),
            expected,
            "{name}"
        );
    }
}

#[test]
fn csv_nosave_stdout_carries_only_the_table_and_stderr_is_silent() {
    let dir = scratch_dir("csv-print-quiet");
    fs::write(dir.join("in.csv"), "id,smiles\n1,C1CCCCC1\n").unwrap();
    let out = biosynfoni(&dir, &["-p", "in.csv"]);
    assert!(out.status.success());
    assert_eq!(
        String::from_utf8_lossy(&out.stdout),
        format!("id,smiles,{KEY_IDS}\n1,C1CCCCC1,{CYCLOHEXANE_COUNTS}\n")
    );
    assert_eq!(String::from_utf8_lossy(&out.stderr), "");
}

#[test]
fn table_names_use_the_last_suffix_only() {
    let dir = scratch_dir("table-multi-dot");
    fs::write(dir.join("my.lib.tsv"), "id\tsmiles\n1\tC1CCCCC1\n").unwrap();
    let out = biosynfoni(&dir, &["-o", "out.csv", "my.lib.tsv"]);
    assert!(
        out.status.success(),
        "{}",
        String::from_utf8_lossy(&out.stderr)
    );
    assert_eq!(
        fs::read_to_string(dir.join("out.csv")).unwrap(),
        format!("id,smiles,{KEY_IDS}\n1,C1CCCCC1,{CYCLOHEXANE_COUNTS}\n")
    );

    fs::write(dir.join("my.lib.csv"), "smiles\nC1CCCCC1\n").unwrap();
    assert!(biosynfoni(&dir, &["my.lib.csv"]).status.success());
    assert!(
        files(&dir)
            .iter()
            .any(|n| n.len() == "MMDD_my.lib_full_1103.csv".len()
                && n.ends_with("_my.lib_full_1103.csv")),
        "{:?}",
        files(&dir)
    );
}

#[test]
fn table_suffixes_match_case_insensitively() {
    let dir = scratch_dir("table-upper");
    fs::write(dir.join("IN.TSV"), "id\tsmiles\n1\tC1CCCCC1\n").unwrap();
    let out = biosynfoni(&dir, &["-o", "OUT.CSV", "IN.TSV"]);
    assert!(
        out.status.success(),
        "{}",
        String::from_utf8_lossy(&out.stderr)
    );
    assert_eq!(
        fs::read_to_string(dir.join("OUT.CSV")).unwrap(),
        format!("id,smiles,{KEY_IDS}\n1,C1CCCCC1,{CYCLOHEXANE_COUNTS}\n")
    );
}

#[test]
fn table_output_is_validated_even_when_printing() {
    let dir = scratch_dir("table-bad-output-print");
    fs::write(dir.join("a.csv"), "smiles\nC1CCCCC1\n").unwrap();
    let out = biosynfoni(&dir, &["-p", "-o", "out.txt", "a.csv"]);
    assert!(!out.status.success());
    assert_eq!(String::from_utf8_lossy(&out.stdout), "");
}

#[test]
fn csv_repr_on_a_foreign_suffix_reads_commas_and_names_the_output_csv() {
    let dir = scratch_dir("csv-repr-default");
    fs::write(dir.join("mols.txt"), "id,smiles\n1,C1CCCCC1\n").unwrap();
    let out = biosynfoni(&dir, &["-r", "csv", "mols.txt"]);
    assert!(
        out.status.success(),
        "{}",
        String::from_utf8_lossy(&out.stderr)
    );
    let names = files(&dir);
    let output = names.iter().find(|n| *n != "mols.txt").unwrap();
    assert!(output.ends_with("_mols_full_1103.csv"), "{names:?}");
    assert_eq!(
        fs::read_to_string(dir.join(output)).unwrap(),
        format!("id,smiles,{KEY_IDS}\n1,C1CCCCC1,{CYCLOHEXANE_COUNTS}\n")
    );
}

/// The `o_hydroxyl_1` count of a printed fingerprint row.
fn hydroxyl_count(output: &Output) -> usize {
    assert!(output.status.success());
    String::from_utf8(output.stdout.clone())
        .unwrap()
        .trim()
        .split(',')
        .nth(30)
        .unwrap()
        .parse()
        .unwrap()
}

#[test]
fn imidic_acid_is_normalised_to_the_amide_unless_the_flag_disables_it() {
    let dir = scratch_dir("tautomers");
    assert_eq!(hydroxyl_count(&biosynfoni(&dir, &["CC(=N)O"])), 0);
    let kept = biosynfoni(&dir, &["--no-tautomer-normalisation", "CC(=N)O"]);
    assert_eq!(hydroxyl_count(&kept), 1);
}

#[test]
fn table_rows_are_normalised_unless_the_flag_disables_it() {
    let dir = scratch_dir("tautomers-table");
    fs::write(dir.join("in.csv"), "smiles\nCC(=N)O\n").unwrap();
    for (flag, want) in [(None, "0"), (Some("--no-tautomer-normalisation"), "1")] {
        let mut args = vec!["-o", "out.csv", "in.csv"];
        args.extend(flag);
        assert!(biosynfoni(&dir, &args).status.success());
        let out = fs::read_to_string(dir.join("out.csv")).unwrap();
        let header: Vec<_> = out.lines().next().unwrap().split(',').collect();
        let row: Vec<_> = out.lines().nth(1).unwrap().split(',').collect();
        let position = header.iter().position(|h| *h == "o_hydroxyl_1").unwrap();
        assert_eq!(row[position], want);
    }
}
