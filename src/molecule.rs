//! Molecules prepared for substructure detection.

use core::fmt::Write;
use core::str::FromStr;
use std::collections::HashMap;

use elements_rs::Element;
use smarts_rs::PreparedTarget;
use smiles_rs::Smiles;
use smiles_rs::atom::Atom;
use smiles_rs::bond::bond_edge::BondEdge;
use smiles_rs::bond::{Bond, BondDescriptor};

use crate::Error;

/// A molecule prepared for substructure detection.
///
/// Explicit hydrogen atoms that RDKit's `MolFromSmiles` would remove
/// (neutral, non-isotopic, bonded to exactly one non-hydrogen atom) are folded
/// into their neighbour's hydrogen count, so SMARTS primitives such as `D`,
/// `X` and `h` see the same graph as in the reference implementation. Atom
/// ids in matches and highlight mappings index [`Molecule::smiles`].
#[derive(Debug, Clone)]
pub struct Molecule {
    target: PreparedTarget,
}

impl Molecule {
    /// Prepares a parsed molecule. Stereochemistry is dropped when explicit
    /// hydrogens are folded; substructure keys do not use it.
    #[must_use]
    pub fn new(smiles: Smiles) -> Self {
        let removable: Vec<bool> = (0..smiles.nodes().len())
            .map(|atom| is_removable_hydrogen(&smiles, atom))
            .collect();
        let smiles = if removable.contains(&true) {
            fold_hydrogens(&smiles, &removable)
                .parse()
                .expect("hydrogen-folded SMILES written from a valid graph parses")
        } else {
            smiles
        };
        Self {
            target: PreparedTarget::new(smiles),
        }
    }

    /// The molecular graph that atom ids refer to.
    #[must_use]
    pub fn smiles(&self) -> &Smiles {
        self.target.target()
    }

    /// The smarts-rs matching target.
    #[must_use]
    pub const fn prepared(&self) -> &PreparedTarget {
        &self.target
    }

    /// Number of atoms, the denominator of coverage.
    #[must_use]
    pub fn atom_count(&self) -> usize {
        self.target.atom_count()
    }
}

impl FromStr for Molecule {
    type Err = Error;

    fn from_str(s: &str) -> Result<Self, Self::Err> {
        Ok(Self::new(s.parse()?))
    }
}

impl From<Smiles> for Molecule {
    fn from(smiles: Smiles) -> Self {
        Self::new(smiles)
    }
}

fn other_end(edge: BondEdge, atom: usize) -> usize {
    let [a, b] = edge.endpoints();
    if a == atom { b } else { a }
}

fn is_removable_hydrogen(smiles: &Smiles, atom_id: usize) -> bool {
    let atom = &smiles.nodes()[atom_id];
    atom.element() == Some(Element::H)
        && atom.isotope_mass_number().is_none()
        && atom.charge_value() == 0
        && smiles.edge_count_for_node(atom_id) == 1
        && smiles
            .edges_for_node(atom_id)
            .all(|edge| smiles.nodes()[other_end(edge, atom_id)].element() != Some(Element::H))
}

/// Writes `smiles` without the `removable` hydrogens, in the original atom
/// order. Bonds between consecutive kept atoms are chained; all others become
/// ring closures, which SMILES permits across `.`.
fn fold_hydrogens(smiles: &Smiles, removable: &[bool]) -> String {
    let atom_count = smiles.nodes().len();
    let mut new_id = vec![usize::MAX; atom_count];
    let mut folded = vec![0u8; atom_count];
    let mut kept = Vec::with_capacity(atom_count);
    for atom in 0..atom_count {
        if removable[atom] {
            let edge = smiles
                .edges_for_node(atom)
                .next()
                .expect("removable H has one bond");
            folded[other_end(edge, atom)] += 1;
        } else {
            new_id[atom] = kept.len();
            kept.push(atom);
        }
    }

    let mut out = String::new();
    let mut ring_of_bond = HashMap::new();
    let mut free_rings: Vec<u32> = Vec::new();
    let mut next_ring = 1;
    let mut freed = Vec::new();
    for (index, &atom) in kept.iter().enumerate() {
        let previous = index.checked_sub(1).map(|i| kept[i]);
        match previous.and_then(|p| smiles.edge_for_node_pair((p, atom))) {
            Some(edge) => write!(out, "{}", descriptor(edge)).unwrap(),
            None if index > 0 => out.push('.'),
            None => {}
        }
        write_atom(&mut out, smiles, atom, folded[atom]);

        for edge in smiles.edges_for_node(atom) {
            let other = other_end(edge, atom);
            if removable[other] || Some(other) == previous || kept.get(index + 1) == Some(&other) {
                continue;
            }
            let key = (atom.min(other), atom.max(other));
            if new_id[other] < index {
                let ring = ring_of_bond
                    .remove(&key)
                    .expect("ring closure opened earlier");
                write!(out, "%({ring})").unwrap();
                freed.push(ring);
            } else {
                let ring = free_rings.pop().unwrap_or_else(|| {
                    next_ring += 1;
                    next_ring - 1
                });
                ring_of_bond.insert(key, ring);
                write!(out, "{}%({ring})", descriptor(edge)).unwrap();
            }
        }
        free_rings.append(&mut freed);
    }
    out
}

fn descriptor(edge: BondEdge) -> BondDescriptor {
    match edge.bond() {
        Bond::Up | Bond::Down => BondDescriptor::new(Bond::Single),
        _ => edge.descriptor(),
    }
}

/// Writes one atom with `folded` extra hydrogens, mirroring RDKit's `RemoveHs`:
/// organic-subset atoms stay unbracketed so the folded hydrogens become
/// implicit, except aromatic heteroatoms, whose hydrogens must be explicit
/// (`[nH]`). Bracket atoms add the folded hydrogens to their count; chirality
/// is dropped because neighbour order changes.
fn write_atom(out: &mut String, smiles: &Smiles, atom_id: usize, folded: u8) {
    let atom = &smiles.nodes()[atom_id];
    let aromatic_heteroatom = atom.aromatic() && atom.element() != Some(Element::C);
    if atom.is_organic_subset_atom() && (folded == 0 || !aromatic_heteroatom) {
        write!(out, "{atom}").unwrap();
        return;
    }
    let hydrogens = if atom.is_bracket_atom() {
        atom.hydrogen_count()
    } else {
        smiles.implicit_hydrogen_count(atom_id)
    };
    let mut builder = Atom::builder()
        .with_symbol(atom.symbol())
        .with_aromatic(atom.aromatic())
        .with_hydrogens(hydrogens + folded)
        .with_charge(atom.charge())
        .with_class(atom.class());
    if let Some(isotope) = atom.isotope_mass_number() {
        builder = builder.with_isotope(isotope);
    }
    write!(out, "{}", builder.build()).unwrap();
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Per atom: (degree, total hydrogens, aromatic).
    fn atoms(smiles: &str) -> Vec<(usize, u8, bool)> {
        let target = Molecule::from_str(smiles).unwrap().target;
        (0..target.atom_count())
            .map(|atom| {
                (
                    target.degree(atom).unwrap(),
                    target.total_hydrogen_count(atom).unwrap(),
                    target.is_aromatic(atom),
                )
            })
            .collect()
    }

    #[test]
    fn folds_removable_hydrogens_into_neighbours() {
        assert_eq!(atoms("[H]OC([H])([H])[H]"), [(1, 1, false), (1, 3, false)]);
        assert_eq!(atoms("[H][C@]1(O)CC1"), atoms("C1(O)CC1"));
        assert_eq!(atoms("[H]c1ccccc1-c1ccccc1"), atoms("c1ccccc1-c1ccccc1"));
        assert_eq!(atoms("[H]/C(C)=C/C"), atoms("C(C)=CC"));
        assert_eq!(atoms("[H]n1cccc1"), atoms("[nH]1cccc1"));
        assert_eq!(atoms("[H][N+](C)(C)C"), atoms("[NH+](C)(C)C"));
    }

    #[test]
    fn keeps_explicit_bond_orders_and_ring_closures() {
        let target = Molecule::from_str("[H]c1ccccc1-c1ccccc1").unwrap().target;
        assert_eq!(target.bond_count(), 13);
        assert!(!target.is_aromatic_bond(5, 6));
        assert!(target.is_ring_bond(0, 5));
    }

    #[test]
    fn keeps_hydrogens_rdkit_keeps() {
        for smiles in ["[2H]C", "[H][H]", "[H+]", "[H-].[Na+]"] {
            assert_eq!(
                Molecule::from_str(smiles).unwrap().atom_count(),
                smiles.parse::<Smiles>().unwrap().nodes().len(),
                "{smiles}"
            );
        }
    }
}
