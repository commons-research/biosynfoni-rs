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

#[test]
fn highlighting_uses_each_keys_colour() {
    let set = SubstructureSet::for_version(Version::default()).unwrap();
    let molecule: Molecule = "CC(=O)CC=O".parse().unwrap();
    let result = set.biosynfoni(&molecule, OverlapAllowance::NONE);
    let mapping = result.highlight_mapping(&molecule);
    assert!(!mapping.atoms.is_empty());
    for colour in mapping.atoms.values() {
        assert!(set.keys().iter().any(|key| key.colour() == *colour));
    }

    let custom = ethanol_result_keys();
    let ethanol: Molecule = "CCO".parse().unwrap();
    let mapping = custom
        .biosynfoni(&ethanol, OverlapAllowance::NONE)
        .highlight_mapping(&ethanol);
    assert!(mapping.atoms.values().all(|colour| *colour == Rgb::GREY));
}
