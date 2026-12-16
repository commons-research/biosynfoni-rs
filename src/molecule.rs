//! Molecules prepared for substructure detection.

use core::str::FromStr;

use elements_rs::Element;
use smarts_rs::PreparedTarget;
use smiles_rs::Smiles;

use crate::Error;
use crate::rewrite::{Rewrite, other_end};
use crate::tautomer;

/// Whether molecule preparation converts a molecule to its canonical tautomer.
///
/// Fingerprints then depend on the molecule, not on how its SMILES places
/// mobile hydrogens: an imidic acid (`N=C(O)`) is fingerprinted as the amide
/// (`NC(=O)`). [`Canonical`](Self::Canonical) is the default;
/// [`Off`](Self::Off) keeps the tautomer as written, which is what the
/// reference implementation does.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub enum TautomerNormalisation {
    /// Replace the molecule by its canonical tautomer.
    #[default]
    Canonical,
    /// Keep the tautomer as written.
    Off,
}

/// A molecule prepared for substructure detection.
///
/// Explicit hydrogen atoms that RDKit's `MolFromSmiles` would remove
/// (neutral, non-isotopic, bonded to exactly one non-hydrogen atom) are folded
/// into their neighbour's hydrogen count, so SMARTS primitives such as `D`,
/// `X` and `h` see the same graph as in the reference implementation. Atom
/// ids in matches and highlight mappings index [`Molecule::smiles`].
///
/// Preparation also converts the molecule to its canonical tautomer unless
/// [`TautomerNormalisation::Off`] is chosen. Tautomerisation moves hydrogens
/// and bond orders only, so heavy atoms keep their ids, and Coverage is
/// computed on the normalised molecule.
#[derive(Debug, Clone)]
pub struct Molecule {
    target: PreparedTarget,
}

impl Molecule {
    /// Prepares a parsed molecule with tautomer normalisation. Stereochemistry
    /// is dropped when explicit hydrogens are folded or a tautomer shift is
    /// applied; substructure keys do not use it.
    #[must_use]
    pub fn new(smiles: Smiles) -> Self {
        Self::with_normalisation(smiles, TautomerNormalisation::default())
    }

    /// Prepares a parsed molecule, normalising its tautomer as `normalisation` says.
    #[must_use]
    pub fn with_normalisation(smiles: Smiles, normalisation: TautomerNormalisation) -> Self {
        let smiles = fold_hydrogens(smiles);
        let smiles = match normalisation {
            TautomerNormalisation::Canonical => tautomer::canonical(smiles),
            TautomerNormalisation::Off => smiles,
        };
        Self {
            target: PreparedTarget::new(smiles),
        }
    }

    /// Parses and prepares a SMILES string, normalising its tautomer as
    /// `normalisation` says.
    ///
    /// # Errors
    /// [`Error::InvalidSmiles`] when smiles-rs rejects `smiles`.
    pub fn parse(smiles: &str, normalisation: TautomerNormalisation) -> Result<Self, Error> {
        Ok(Self::with_normalisation(smiles.parse()?, normalisation))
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

/// Folds the hydrogens RDKit's `RemoveHs` removes into their neighbours.
fn fold_hydrogens(smiles: Smiles) -> Smiles {
    let atom_count = smiles.nodes().len();
    let mut rewrite = Rewrite::new(atom_count);
    for atom in 0..atom_count {
        if is_removable_hydrogen(&smiles, atom) {
            let edge = smiles
                .edges_for_node(atom)
                .next()
                .expect("removable H has one bond");
            rewrite.removed[atom] = true;
            rewrite.hydrogen_delta[other_end(edge, atom)] += 1;
        }
    }
    if rewrite.removed.contains(&true) {
        rewrite.apply(&smiles)
    } else {
        smiles
    }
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
