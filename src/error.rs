use core::fmt;

use smarts_rs::{SmartsMatchError, SmartsParseError};
use smiles_rs::SmilesErrorWithSpan;

/// Errors raised while building substructure sets or parsing molecules.
#[derive(Debug)]
pub enum Error {
    /// smiles-rs rejected the molecule.
    InvalidSmiles(SmilesErrorWithSpan),
    /// smarts-rs could not parse a substructure pattern.
    InvalidSmarts {
        /// The offending pattern.
        smarts: String,
        /// Parser error.
        source: SmartsParseError,
    },
    /// smarts-rs parsed a substructure pattern but cannot match it.
    UnsupportedSmarts {
        /// The offending pattern.
        smarts: String,
        /// Matcher error.
        source: SmartsMatchError,
    },
    /// A custom substructure set repeats a key id.
    DuplicateKey(String),
    /// No fingerprint version has this name.
    UnknownVersion(String),
}

impl fmt::Display for Error {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::InvalidSmiles(error) => write!(f, "invalid SMILES: {error}"),
            Self::InvalidSmarts { smarts, source } => {
                write!(f, "invalid SMARTS {smarts}: {source}")
            }
            Self::UnsupportedSmarts { smarts, source } => {
                write!(f, "unsupported SMARTS {smarts}: {source}")
            }
            Self::DuplicateKey(id) => write!(f, "duplicate substructure key id: {id}"),
            Self::UnknownVersion(name) => write!(f, "unknown fingerprint version: {name}"),
        }
    }
}

impl core::error::Error for Error {
    fn source(&self) -> Option<&(dyn core::error::Error + 'static)> {
        match self {
            // SmilesErrorWithSpan implements Display only; Display includes it.
            Self::InvalidSmiles(_) | Self::DuplicateKey(_) | Self::UnknownVersion(_) => None,
            Self::InvalidSmarts { source, .. } => Some(source),
            Self::UnsupportedSmarts { source, .. } => Some(source),
        }
    }
}

impl From<SmilesErrorWithSpan> for Error {
    fn from(error: SmilesErrorWithSpan) -> Self {
        Self::InvalidSmiles(error)
    }
}
