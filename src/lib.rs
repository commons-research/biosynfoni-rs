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
//! ```
//!
//! Atom ids in matches and highlight mappings index [`Molecule::smiles`].
//! SMILES containing wildcard atoms (`*`) are rejected by smiles-rs.

mod error;
mod fingerprint;
mod molecule;
pub mod similarity;
mod substructures;
mod version;

pub use error::Error;
pub use fingerprint::{
    Biosynfoni, HighlightMapping, MAX_MATCHES_PER_SUBSTRUCTURE, OverlapAllowance, SubstructureSet,
    fingerprint, highlight_mapping,
};
pub use molecule::Molecule;
pub use smiles_rs::Smiles;
pub use substructures::{Pathway, Rgb, SUBSTRUCTURES, Substructure};
pub use version::Version;

#[doc = include_str!("../README.md")]
#[cfg(doctest)]
pub struct ReadmeDoctests;
