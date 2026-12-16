//! The spec's outcome on real data: with tautomer normalisation on, no LOTUS 2D group
//! (InChIKey first block) holds tautomers of one molecule with different Fingerprints.
//!
//! Ignored by default; it needs the LOTUS metadata table (`260413_frozen_metadata.csv`):
//!
//! ```sh
//! BIOSYNFONI_LOTUS_CSV=260413_frozen_metadata.csv \
//!     cargo test --release --test lotus -- --ignored --nocapture
//! ```

use std::collections::hash_map::DefaultHasher;
use std::collections::{BTreeMap, BTreeSet};
use std::env;
use std::hash::{Hash, Hasher};
use std::path::Path;

use biosynfoni_rs::{Molecule, OverlapAllowance, SubstructureSet, TautomerNormalisation};

const PATH_VARIABLE: &str = "BIOSYNFONI_LOTUS_CSV";

/// One distinct structure of a group.
struct Member {
    inchikey: String,
    /// `structure_smiles`, backslashes unescaped.
    smiles: String,
    formula: String,
}

/// A group whose members have different Fingerprints.
struct Conflict<'a> {
    block: &'a str,
    members: Vec<(&'a Member, Vec<usize>)>,
}

/// Why a group keeps more than one Fingerprint.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
enum Kind {
    /// Members with the same formula and charged atoms have different Fingerprints: a
    /// tautomer conflict.
    Tautomer,
    /// Only members that differ in formula, net charge or where the charges sit have
    /// different Fingerprints: not tautomerism.
    ChargeOrFormula,
}

/// Distinct `(InChIKey, SMILES)` members of the groups with more than one SMILES, by InChIKey first
/// block, and the number of groups in the table.
fn read_groups(path: &Path) -> (BTreeMap<String, Vec<Member>>, usize) {
    let mut reader = csv::ReaderBuilder::new()
        .flexible(true)
        .from_path(path)
        .unwrap_or_else(|e| panic!("{}: {e}", path.display()));
    let headers = reader.headers().unwrap().clone();
    let column = |name: &str| {
        headers
            .iter()
            .position(|h| h == name)
            .unwrap_or_else(|| panic!("no column {name}"))
    };
    let (key, smiles, formula) = (
        column("structure_inchikey"),
        column("structure_smiles"),
        column("structure_molecular_formula"),
    );
    let mut groups: BTreeMap<String, Vec<Member>> = BTreeMap::new();
    let mut seen = BTreeSet::new();
    for record in reader.records() {
        let Ok(record) = record else { continue };
        let (Some(inchikey), Some(smi)) = (record.get(key), record.get(smiles)) else {
            continue;
        };
        let Some((block, _)) = inchikey.split_once('-') else {
            continue;
        };
        if smi.is_empty() || !seen.insert((inchikey.to_owned(), smi.to_owned())) {
            continue;
        }
        groups.entry(block.to_owned()).or_default().push(Member {
            inchikey: inchikey.to_owned(),
            // LOTUS writes `\` as `\\` in this column.
            smiles: smi.replace("\\\\", "\\"),
            formula: record.get(formula).unwrap_or_default().to_owned(),
        });
    }
    let total = groups.len();
    groups.retain(|_, members| members.len() > 1);
    (groups, total)
}

/// Rounds of neighbour colour refinement that tell the atoms of a molecule apart.
const REFINEMENT_ROUNDS: usize = 6;

/// The net charge of a SMILES as written and its charged atoms, sorted, each as
/// its element, charge and a colour of its place in the heavy-atom graph.
///
/// Atoms get their colour from neighbour colour refinement over elements and
/// connectivity alone, ignoring bond orders and hydrogens, so the colour of an
/// atom is the same in every tautomer. The members of a LOTUS group share their
/// heavy-atom graph (same InChIKey first block), so equal charged atoms mean
/// the charges sit on the same atoms, up to the graph's symmetry.
fn charged_atoms(smiles: &str) -> (i32, Vec<(String, i8, u64)>) {
    let molecule = Molecule::parse(smiles, TautomerNormalisation::Off).unwrap();
    let smiles = molecule.smiles();
    let atoms = smiles.nodes();
    let neighbours = |atom: usize| {
        smiles
            .edges_for_node(atom)
            .map(move |edge| {
                let [a, b] = edge.endpoints();
                if a == atom { b } else { a }
            })
            .collect::<Vec<_>>()
    };
    let mut colours: Vec<u64> = atoms
        .iter()
        .map(|atom| hash(&format!("{:?}", atom.element())))
        .collect();
    for _ in 0..REFINEMENT_ROUNDS {
        colours = (0..atoms.len())
            .map(|atom| {
                let mut around: Vec<u64> = neighbours(atom).iter().map(|&n| colours[n]).collect();
                around.sort_unstable();
                hash(&(colours[atom], around))
            })
            .collect();
    }
    let mut net = 0;
    let mut charged = Vec::new();
    for (atom, data) in atoms.iter().enumerate() {
        net += i32::from(data.charge_value());
        if data.charge_value() != 0 {
            charged.push((
                format!("{:?}", data.element()),
                data.charge_value(),
                colours[atom],
            ));
        }
    }
    charged.sort();
    (net, charged)
}

fn hash(value: &(impl Hash + ?Sized)) -> u64 {
    let mut hasher = DefaultHasher::new();
    value.hash(&mut hasher);
    hasher.finish()
}

/// The members of a group that are tautomers of each other, grouped by what tautomers
/// share: one formula and the same charged atoms, so that only hydrogens and bond orders
/// move between them. Members that differ in formula or net charge (protonation states),
/// or whose charges sit on different atoms (a proton and its charge hopping between
/// sites), are not tautomers: charge standardisation is outside tautomer normalisation.
///
/// Returns the classes whose members have different Fingerprints, each a tautomer
/// conflict, whatever else the group holds.
fn tautomer_conflicts<'a>(
    members: &[(&'a Member, Vec<usize>)],
) -> Vec<Vec<(&'a Member, Vec<usize>)>> {
    let mut classes: BTreeMap<_, Vec<(&Member, Vec<usize>)>> = BTreeMap::new();
    for (member, fingerprint) in members {
        classes
            .entry((&member.formula, charged_atoms(&member.smiles)))
            .or_default()
            .push((member, fingerprint.clone()));
    }
    classes
        .into_values()
        .filter(|class| {
            class
                .iter()
                .any(|(_, fingerprint)| *fingerprint != class[0].1)
        })
        .collect()
}

#[test]
#[ignore = "needs the LOTUS metadata table in BIOSYNFONI_LOTUS_CSV"]
fn lotus_groups_have_no_tautomer_conflict_with_normalisation_on() {
    let path = env::var(PATH_VARIABLE).unwrap_or_else(|_| panic!("set {PATH_VARIABLE}"));
    let (groups, group_count) = read_groups(Path::new(&path));
    println!(
        "{group_count} groups, {} with more than one SMILES",
        groups.len()
    );

    let set = SubstructureSet::default_version();
    let mut conflicts: BTreeMap<Kind, Vec<Conflict>> = BTreeMap::new();
    let mut unparsed = Vec::new();
    for (block, members) in &groups {
        let smiles: Vec<&str> = members.iter().map(|m| m.smiles.as_str()).collect();
        let results = set.fingerprints(
            &smiles,
            OverlapAllowance::ALL,
            TautomerNormalisation::Canonical,
        );
        let mut parsed = Vec::new();
        for (member, result) in members.iter().zip(results) {
            match result {
                Ok(fingerprint) => parsed.push((member, fingerprint)),
                Err(error) => unparsed.push(format!("{block} {} {error}", member.smiles)),
            }
        }
        let distinct: BTreeSet<_> = parsed.iter().map(|(_, fingerprint)| fingerprint).collect();
        if distinct.len() > 1 {
            let tautomers = tautomer_conflicts(&parsed);
            if tautomers.is_empty() {
                conflicts
                    .entry(Kind::ChargeOrFormula)
                    .or_default()
                    .push(Conflict {
                        block,
                        members: parsed,
                    });
            }
            for class in tautomers {
                conflicts.entry(Kind::Tautomer).or_default().push(Conflict {
                    block,
                    members: class,
                });
            }
        }
    }

    for (kind, listed) in &conflicts {
        println!(
            "== {kind:?}: {} groups with different Fingerprints",
            listed.len()
        );
        for conflict in listed {
            println!("{}", conflict.block);
            for (member, fingerprint) in &conflict.members {
                println!("  {} {} {fingerprint:?}", member.inchikey, member.smiles);
            }
        }
    }
    println!(
        "conflict groups: {} tautomer, {} charge or formula (not tautomers, listed above); {} SMILES did not parse",
        conflicts.get(&Kind::Tautomer).map_or(0, Vec::len),
        conflicts.get(&Kind::ChargeOrFormula).map_or(0, Vec::len),
        unparsed.len(),
    );
    for line in &unparsed {
        println!("unparsed: {line}");
    }
    assert!(
        !conflicts.contains_key(&Kind::Tautomer),
        "tautomer conflicts remain, see the list above"
    );
    assert!(unparsed.is_empty(), "SMILES that do not parse, see above");
}

fn member(inchikey: &str, smiles: &str, formula: &str) -> Member {
    Member {
        inchikey: inchikey.to_owned(),
        smiles: smiles.to_owned(),
        formula: formula.to_owned(),
    }
}

#[test]
fn a_protonated_member_does_not_hide_a_tautomer_conflict_in_its_group() {
    let amide = member("A", "CC(N)=O", "C2H5NO");
    let imidic = member("B", "CC(=N)O", "C2H5NO");
    let cation = member("C", "CC(=O)[NH3+]", "C2H6NO+");
    // Two tautomers whose Fingerprints differ, next to a cation whose Fingerprint differs too.
    let group = [(&amide, vec![1]), (&imidic, vec![2]), (&cation, vec![3])];
    let conflicts = tautomer_conflicts(&group);
    assert_eq!(conflicts.len(), 1);
    let keys: Vec<_> = conflicts[0]
        .iter()
        .map(|(m, _)| m.inchikey.as_str())
        .collect();
    assert_eq!(keys, ["A", "B"]);
    // Protonation states with different Fingerprints are not a tautomer conflict.
    assert!(tautomer_conflicts(&[(&amide, vec![1]), (&cation, vec![3])]).is_empty());
    // Tautomers with one Fingerprint are none either.
    assert!(
        tautomer_conflicts(&[(&amide, vec![1]), (&imidic, vec![1]), (&cation, vec![3])]).is_empty()
    );
}
