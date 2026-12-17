//! Biosynfoni: a biosynformatic count fingerprint for natural product research.
//!
//! Each fingerprint position counts the matches of one substructure key: a
//! biosynthetic building block, sugar, coenzyme, amino acid, heteroatom group,
//! or carbon ring. SMILES parsing uses [`smiles_rs`]; SMARTS parsing and
//! substructure matching use [`smarts_rs`].
//!
//! ```
//! use biosynfoni_rs::{Molecule, OverlapAllowance, SubstructureSet};
//!
//! // Default version, all overlap allowed.
//! let fp = biosynfoni_rs::fingerprint("CC(=O)CC=O").unwrap();
//! assert_eq!(fp.len(), 39);
//!
//! // Matches, blocked overlap and coverage.
//! let molecule: Molecule = "CC(=O)CC=O".parse().unwrap();
//! let result = SubstructureSet::default_version().biosynfoni(&molecule, OverlapAllowance::NONE);
//! assert_eq!(result.coverage(), 1.0);
//!
//! // Custom keys are named; results are read by key.
//! let set = SubstructureSet::from_keys([("carbon", "[#6]"), ("oxygen", "[#8]")]).unwrap();
//! let ethanol: Molecule = "CCO".parse().unwrap();
//! let result = set.biosynfoni(&ethanol, OverlapAllowance::ALL);
//! assert_eq!(result.matches_for("carbon").map(|m| m.len()), Some(2));
//! assert_eq!(result.matches_for("oxygen").and_then(|m| m.get(0)), Some(&[2][..]));
//! assert!(result.matches_for("nitrogen").is_none());
//! ```
//!
//! Molecules are converted to their canonical tautomer before detection (see
//! [`TautomerNormalisation`]), so tautomers of one molecule share a Fingerprint;
//! [`TautomerNormalisation::Off`] keeps the tautomer as written.
//!
//! Atom ids in matches and highlight mappings index [`Molecule::smiles`].
//! SMILES containing wildcard atoms (`*`) are rejected by smiles-rs.

mod error;
mod fingerprint;
mod molecule;
mod rewrite;
pub mod similarity;
mod substructures;
mod tautomer;
mod version;

pub use error::Error;
pub use fingerprint::{
    Biosynfoni, HighlightMapping, MAX_MATCHES_PER_SUBSTRUCTURE, Matches, MatchesIter,
    OverlapAllowance, SubstructureKey, SubstructureSet, fingerprint, highlight_mapping,
};
pub use molecule::{Molecule, TautomerNormalisation};
pub use smiles_rs::Smiles;
pub use substructures::{Pathway, Rgb, SUBSTRUCTURES, Substructure};
pub use version::Version;

#[doc = include_str!("../README.md")]
#[cfg(doctest)]
pub struct ReadmeDoctests;
