//! Named substructure keys through the public interface.

use std::collections::BTreeMap;

use biosynfoni_rs::{
    Error, Molecule, OverlapAllowance, Pathway, Rgb, SubstructureSet, Version, highlight_mapping,
};

fn carbon_oxygen_set() -> SubstructureSet {
    SubstructureSet::from_keys([("carbon", "[#6]"), ("oxygen", "[#8]")]).unwrap()
}

#[test]
fn custom_keys_are_exposed_in_order_without_catalogue_entry() {
    let set = carbon_oxygen_set();
    let ids: Vec<_> = set.keys().iter().map(|key| key.id()).collect();
    assert_eq!(ids, ["carbon", "oxygen"]);
    assert_eq!(set.keys()[1].smarts(), "[#8]");
    assert!(set.keys()[0].substructure().is_none());
    assert_eq!(set.keys()[0].colour(), Rgb::GREY);
}

#[test]
fn keyed_iteration_and_lookup_return_the_keys_matches() {
    let set = carbon_oxygen_set();
    let ethanol: Molecule = "CCO".parse().unwrap();
    let result = set.biosynfoni(&ethanol, OverlapAllowance::ALL);

    let counts: Vec<_> = result
        .iter()
        .map(|(key, matches)| (key.id(), matches.len()))
        .collect();
    assert_eq!(counts, [("carbon", 2), ("oxygen", 1)]);

    let oxygen = result.matches_for("oxygen").unwrap();
    assert_eq!(oxygen.len(), 1);
    assert!(!oxygen.is_empty());
    assert_eq!(oxygen.get(0), Some(&[2][..]));
    assert_eq!(oxygen.get(1), None);
    assert_eq!(result.matches_for("carbon").unwrap().len(), 2);
    assert!(result.matches_for("nitrogen").is_none());
}

#[test]
fn matches_iterate_atom_ids_in_query_atom_order() {
    let set = SubstructureSet::from_keys([("carbonyl", "[#6]=[#8]")]).unwrap();
    let acetaldehyde: Molecule = "CC=O".parse().unwrap();
    let result = set.biosynfoni(&acetaldehyde, OverlapAllowance::ALL);
    let matches = result.matches_for("carbonyl").unwrap();

    let iter = matches.iter();
    assert_eq!(iter.len(), 1);
    assert_eq!(iter.collect::<Vec<_>>(), [&[1, 2][..]]);

    let mut looped = Vec::new();
    for atoms in matches {
        looped.push(atoms.to_vec());
    }
    assert_eq!(looped, [[1, 2]]);
}

#[test]
fn zero_atom_pattern_gives_an_empty_view() {
    let set = SubstructureSet::from_keys([("nothing", "")]).unwrap();
    let ethanol: Molecule = "CCO".parse().unwrap();
    let result = set.biosynfoni(&ethanol, OverlapAllowance::NONE);
    let matches = result.matches_for("nothing").unwrap();
    assert_eq!(matches.len(), 0);
    assert!(matches.is_empty());
    assert_eq!(matches.get(0), None);
    assert_eq!(matches.iter().count(), 0);
    assert_eq!(result.fingerprint(), [0]);
    assert_eq!(result.coverage(), 0.0);
}

#[test]
fn duplicate_custom_id_is_rejected_naming_the_id() {
    let error =
        SubstructureSet::from_keys([("x", "[#6]"), ("y", "[#8]"), ("x", "[#7]")]).unwrap_err();
    assert!(
        matches!(&error, Error::DuplicateKey(id) if id == "x"),
        "{error}"
    );
    assert!(error.to_string().contains('x'));
}

#[test]
fn invalid_custom_smarts_keeps_its_error() {
    let error = SubstructureSet::from_keys([("bad", "[#6")]).unwrap_err();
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
fn highlighting_colours_each_atom_and_bond_by_its_keys_pathway() {
    // Phenylalanine: the phenylpropane unit (ring atoms 0-5, side chain 6, 7, 9)
    // is shikimate; the amine nitrogen (8) is an amino acid on its own.
    let molecule: Molecule = "c1ccccc1CC(N)C(=O)O".parse().unwrap();
    let mapping = highlight_mapping(&molecule);
    let shikimate = Pathway::Shikimate.colour();
    let amino_acid = Pathway::AminoAcid.colour();

    let mut atoms: BTreeMap<usize, Rgb> = [0, 1, 2, 3, 4, 5, 6, 7, 9]
        .into_iter()
        .map(|atom| (atom, shikimate))
        .collect();
    atoms.insert(8, amino_acid);
    assert_eq!(mapping.atoms, atoms);

    let bonds: BTreeMap<(usize, usize), Rgb> = [
        (0, 1),
        (0, 5),
        (1, 2),
        (2, 3),
        (3, 4),
        (4, 5),
        (5, 6),
        (6, 7),
        (7, 9),
    ]
    .into_iter()
    .map(|bond| (bond, shikimate))
    .collect();
    assert_eq!(mapping.bonds, bonds);
}

#[test]
fn highlighting_a_default_version_result_colours_acetyl_units_as_acetate() {
    // Two separate acetyl units: both acetate, no bond between them.
    let molecule: Molecule = "CC(=O)CC=O".parse().unwrap();
    let set = SubstructureSet::for_version(Version::default()).unwrap();
    let mapping = set
        .biosynfoni(&molecule, OverlapAllowance::NONE)
        .highlight_mapping();
    let acetate = Pathway::Acetate.colour();
    assert_eq!(mapping.atoms, (0..6).map(|atom| (atom, acetate)).collect());
    assert_eq!(
        mapping.bonds,
        [(0, 1), (1, 2), (3, 4), (4, 5)]
            .into_iter()
            .map(|bond| (bond, acetate))
            .collect()
    );
}

#[test]
fn highlighting_a_custom_set_result_is_grey() {
    let ethanol: Molecule = "CCO".parse().unwrap();
    let mapping = carbon_oxygen_set()
        .biosynfoni(&ethanol, OverlapAllowance::NONE)
        .highlight_mapping();
    assert_eq!(mapping.atoms.len(), 3);
    assert!(mapping.atoms.values().all(|c| *c == Rgb::GREY));
    assert!(mapping.bonds.values().all(|c| *c == Rgb::GREY));
}

#[test]
fn results_compare_by_keys_and_matches() {
    let set = carbon_oxygen_set();
    let same_keys = carbon_oxygen_set();
    let other_keys =
        SubstructureSet::from_keys([("carbon", "[#6]"), ("nitrogen", "[#7]")]).unwrap();
    let ethanol: Molecule = "CCO".parse().unwrap();
    let methanol: Molecule = "CO".parse().unwrap();

    let result = set.biosynfoni(&ethanol, OverlapAllowance::ALL);
    assert_eq!(result, set.biosynfoni(&ethanol, OverlapAllowance::ALL));
    assert_eq!(
        result,
        same_keys.biosynfoni(&ethanol, OverlapAllowance::ALL)
    );
    assert_ne!(result, set.biosynfoni(&methanol, OverlapAllowance::ALL));
    assert_ne!(
        result,
        other_keys.biosynfoni(&ethanol, OverlapAllowance::ALL)
    );
}

#[test]
fn keys_compare_by_id_smarts_and_catalogue_entry() {
    let set = carbon_oxygen_set();
    assert_eq!(set.keys()[0], carbon_oxygen_set().keys()[0]);
    assert_ne!(set.keys()[0], set.keys()[1]);

    let renamed = SubstructureSet::from_keys([("c", "[#6]")]).unwrap();
    assert_ne!(set.keys()[0], renamed.keys()[0]);

    let version = SubstructureSet::default_version();
    assert_eq!(version.keys()[0], version.keys()[0].clone());
    assert_ne!(version.keys()[0], version.keys()[1]);
}
