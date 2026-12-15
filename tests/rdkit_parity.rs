//! Parity with the Python Biosynfoni package (RDKit backend).

mod rdkit_reference;

use biosynfoni_rs::{Biosynfoni, Molecule, OverlapAllowance, SubstructureSet};
use rdkit_reference::CASES;

fn target(smiles: &str) -> Molecule {
    smiles.parse().unwrap_or_else(|e| panic!("{smiles}: {e}"))
}

fn diff(
    label: &str,
    smiles: &str,
    result: &Biosynfoni<'_>,
    got: &[usize],
    want: &[usize],
) -> Option<String> {
    assert_eq!(got.len(), want.len(), "{label} {smiles}: length mismatch");
    let mismatches: Vec<String> = result
        .iter()
        .zip(got.iter().zip(want))
        .filter(|(_, (g, w))| g != w)
        .map(|((key, _), (g, w))| format!("{}: got {g}, want {w}", key.id()))
        .collect();
    (!mismatches.is_empty()).then(|| format!("{label} {smiles}: {}", mismatches.join("; ")))
}

#[test]
fn full_overlap_fingerprint_and_coverage_match_rdkit() {
    let set = SubstructureSet::default_version();
    let mut failures = Vec::new();
    for case in CASES {
        let target = target(case.smiles);
        let fast = set.fingerprint(&target);
        let result = set.biosynfoni(&target, OverlapAllowance::ALL);
        assert_eq!(fast, result.fingerprint(), "{}", case.smiles);
        failures.extend(diff("full", case.smiles, &result, &fast, &case.fingerprint));
        if (result.coverage() - case.coverage).abs() > 1e-9 {
            failures.push(format!(
                "coverage {}: got {}, want {}",
                case.smiles,
                result.coverage(),
                case.coverage
            ));
        }
    }
    assert!(failures.is_empty(), "\n{}", failures.join("\n"));
}

#[test]
fn inter_blocked_fingerprint_matches_rdkit() {
    let set = SubstructureSet::default_version();
    let overlap = OverlapAllowance {
        intersub: false,
        intrasub: true,
    };
    let failures: Vec<String> = CASES
        .iter()
        .filter_map(|case| {
            let result = set.biosynfoni(&target(case.smiles), overlap);
            let got = result.fingerprint();
            diff("inter", case.smiles, &result, &got, &case.inter_blocked)
        })
        .collect();
    assert!(failures.is_empty(), "\n{}", failures.join("\n"));
}

/// Intra-substructure blocking keeps matches greedily in discovery order.
/// RDKit discovers matches in bond order, which smiles-rs does not expose, so
/// ties between overlapping matches can resolve differently. In quercetin,
/// RDKit keeps a different isoprene match, which cascades to later keys.
const BLOCKING_ORDER_DIVERGENCE: &[&str] = &["O=c1c(O)c(-c2ccc(O)c(O)c2)oc2cc(O)cc(O)c12"];

#[test]
fn blocked_fingerprint_and_coverage_match_rdkit() {
    let set = SubstructureSet::default_version();
    let mut failures = Vec::new();
    for case in CASES {
        if BLOCKING_ORDER_DIVERGENCE.contains(&case.smiles) {
            continue;
        }
        let result = set.biosynfoni(&target(case.smiles), OverlapAllowance::NONE);
        failures.extend(diff(
            "blocked",
            case.smiles,
            &result,
            &result.fingerprint(),
            &case.blocked,
        ));
        if (result.coverage() - case.coverage_blocked).abs() > 1e-9 {
            failures.push(format!(
                "blocked coverage {}: got {}, want {}",
                case.smiles,
                result.coverage(),
                case.coverage_blocked
            ));
        }
    }
    assert!(failures.is_empty(), "\n{}", failures.join("\n"));
}
