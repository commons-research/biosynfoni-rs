//! Named substructure keys through the public interface.

use biosynfoni_rs::{Error, Molecule, OverlapAllowance, Rgb, SubstructureSet, Version};

fn ethanol_result_keys() -> SubstructureSet {
    SubstructureSet::from_smarts([("carbon", "[#6]"), ("oxygen", "[#8]")]).unwrap()
}

#[test]
fn custom_keys_are_exposed_in_order_without_catalogue_entry() {
    let set = ethanol_result_keys();
    let ids: Vec<_> = set.keys().iter().map(|key| key.id()).collect();
    assert_eq!(ids, ["carbon", "oxygen"]);
    assert_eq!(set.keys()[1].smarts(), "[#8]");
    assert!(set.keys()[0].substructure().is_none());
    assert_eq!(set.keys()[0].colour(), Rgb::GREY);
}

#[test]
fn keyed_iteration_and_lookup_return_the_keys_matches() {
    let set = ethanol_result_keys();
    let ethanol: Molecule = "CCO".parse().unwrap();
    let result = set.biosynfoni(&ethanol, OverlapAllowance::ALL);

    let counts: Vec<_> = result
        .iter()
        .map(|(key, matches)| (key.id(), matches.len()))
        .collect();
    assert_eq!(counts, [("carbon", 2), ("oxygen", 1)]);

    let oxygen = result.matches_for("oxygen").unwrap();
    assert_eq!(oxygen, [Box::<[usize]>::from([2])]);
    assert_eq!(result.matches_for("carbon").unwrap().len(), 2);
    assert!(result.matches_for("nitrogen").is_none());
}

#[test]
fn duplicate_custom_id_is_rejected_naming_the_id() {
    let error =
        SubstructureSet::from_smarts([("x", "[#6]"), ("y", "[#8]"), ("x", "[#7]")]).unwrap_err();
    assert!(
        matches!(&error, Error::DuplicateKey(id) if id == "x"),
        "{error}"
    );
    assert!(error.to_string().contains('x'));
}

#[test]
fn invalid_custom_smarts_keeps_its_error() {
    let error = SubstructureSet::from_smarts([("bad", "[#6")]).unwrap_err();
    assert!(matches!(error, Error::InvalidSmarts { .. }));
}

#[test]
fn version_sets_carry_catalogue_keys_in_version_order() {
    let set = SubstructureSet::for_version(Version::Regular1008).unwrap();
    let ids: Vec<_> = set.keys().iter().map(|key| key.id()).collect();
    assert_eq!(ids, Version::Regular1008.substructure_ids());
    for key in set.keys() {
        let entry = key.substructure().unwrap();
        assert_eq!(entry.id, key.id());
        assert_eq!(entry.smarts, key.smarts());
        assert_eq!(entry.colour(), key.colour());
    }
}

fn assert_highlight_follows_keys(smiles: &str, overlap: OverlapAllowance) {
    let set = SubstructureSet::for_version(Version::default()).unwrap();
    let molecule: Molecule = smiles.parse().unwrap();
    let result = set.biosynfoni(&molecule, overlap);
    let mapping = result.highlight_mapping(&molecule);

    // Later keys win ties, so iterating in order and overwriting gives the expectation.
    let mut atoms = std::collections::BTreeMap::new();
    let mut bonds = std::collections::BTreeMap::new();
    for (key, matches) in result.iter() {
        for m in matches {
            for &a in m.iter() {
                atoms.insert(a, key.colour());
                for &b in m.iter().filter(|&&b| a < b) {
                    if mapping.bonds.contains_key(&(a, b)) {
                        bonds.insert((a, b), key.colour());
                    }
                }
            }
        }
    }
    assert!(!atoms.is_empty());
    assert_eq!(mapping.atoms, atoms);
    assert_eq!(mapping.bonds, bonds);
    assert!(!mapping.bonds.is_empty());
}

#[test]
fn highlighting_assigns_each_matched_atom_its_keys_pathway_colour() {
    assert_highlight_follows_keys("CC(=O)CC=O", OverlapAllowance::NONE);
    assert_highlight_follows_keys("CC(=O)CC=O", OverlapAllowance::ALL);
}

#[test]
fn highlighting_a_custom_set_result_is_grey() {
    let ethanol: Molecule = "CCO".parse().unwrap();
    let mapping = ethanol_result_keys()
        .biosynfoni(&ethanol, OverlapAllowance::NONE)
        .highlight_mapping(&ethanol);
    assert_eq!(mapping.atoms.len(), 3);
    assert!(mapping.atoms.values().all(|c| *c == Rgb::GREY));
    assert!(mapping.bonds.values().all(|c| *c == Rgb::GREY));
}
