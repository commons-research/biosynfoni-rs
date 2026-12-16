//! Batch Fingerprints through the public interface.

use biosynfoni_rs::{Error, OverlapAllowance, SubstructureSet, TautomerNormalisation};

const KETO_ALDEHYDE: &str = "CC(=O)CC=O";
const CYCLOHEXANE: &str = "C1CCCCC1";

/// Expected counts as sparse `(position, count)` pairs; every other position is 0.
fn dense(sparse: &[(usize, usize)]) -> Vec<usize> {
    let mut counts = vec![0; 39];
    for &(position, count) in sparse {
        counts[position] = count;
    }
    counts
}

fn keto_aldehyde_all() -> Vec<usize> {
    dense(&[(17, 3), (18, 1), (19, 3), (20, 1)])
}

fn cyclohexane_all() -> Vec<usize> {
    dense(&[(19, 6), (34, 1)])
}

fn default_set() -> &'static SubstructureSet {
    SubstructureSet::default_version()
}

#[test]
fn fingerprints_equal_fixed_counts_in_input_order() {
    let batch = [KETO_ALDEHYDE, CYCLOHEXANE, KETO_ALDEHYDE];
    let results = default_set().fingerprints(
        &batch,
        OverlapAllowance::ALL,
        TautomerNormalisation::Canonical,
    );
    let counts: Vec<_> = results.into_iter().map(Result::unwrap).collect();
    assert_eq!(
        counts,
        [keto_aldehyde_all(), cyclohexane_all(), keto_aldehyde_all()]
    );
}

#[test]
fn invalid_smiles_fails_only_at_its_index() {
    let batch = vec![
        KETO_ALDEHYDE.to_string(),
        "C(".to_string(),
        CYCLOHEXANE.to_string(),
    ];
    let results = default_set().fingerprints(
        &batch,
        OverlapAllowance::ALL,
        TautomerNormalisation::Canonical,
    );
    assert_eq!(results.len(), 3);
    assert_eq!(results[0].as_ref().unwrap(), &keto_aldehyde_all());
    assert!(matches!(results[1], Err(Error::InvalidSmiles(_))));
    assert_eq!(results[2].as_ref().unwrap(), &cyclohexane_all());
}

#[test]
fn blocked_overlap_gives_different_fixed_counts() {
    let batch = [KETO_ALDEHYDE, CYCLOHEXANE];
    let results = default_set().fingerprints(
        &batch,
        OverlapAllowance::NONE,
        TautomerNormalisation::Canonical,
    );
    let counts: Vec<_> = results.into_iter().map(Result::unwrap).collect();
    assert_eq!(counts, [dense(&[(17, 2)]), dense(&[(19, 3)])]);
}

#[test]
fn coverage_is_returned_with_counts_and_errors_stay_in_place() {
    let batch = [KETO_ALDEHYDE, "C(", CYCLOHEXANE];
    let results = default_set().fingerprints_with_coverage(
        &batch,
        OverlapAllowance::NONE,
        TautomerNormalisation::Canonical,
    );
    assert_eq!(results[0].as_ref().unwrap(), &(dense(&[(17, 2)]), 1.0));
    assert!(matches!(results[1], Err(Error::InvalidSmiles(_))));
    assert_eq!(results[2].as_ref().unwrap(), &(dense(&[(19, 3)]), 1.0));
}

#[test]
fn empty_batch_gives_empty_results() {
    let none: [&str; 0] = [];
    assert!(
        default_set()
            .fingerprints(
                &none,
                OverlapAllowance::ALL,
                TautomerNormalisation::Canonical
            )
            .is_empty()
    );
}
