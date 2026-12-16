use smarts_rs::{SmartsMatchError, SmartsParseError};
use smiles_rs::SmilesErrorWithSpan;

/// Errors raised while building substructure sets or parsing molecules.
#[derive(Debug, thiserror::Error)]
pub enum Error {
    /// smiles-rs rejected the molecule.
    // SmilesErrorWithSpan implements Display only, so it cannot be a `#[from]`/`#[source]`.
    #[error("invalid SMILES: {0}")]
    InvalidSmiles(SmilesErrorWithSpan),
    /// smarts-rs could not parse a substructure pattern.
    #[error("invalid SMARTS {smarts}: {source}")]
    InvalidSmarts {
        /// The offending pattern.
        smarts: String,
        /// Parser error.
        source: SmartsParseError,
    },
    /// smarts-rs parsed a substructure pattern but cannot match it.
    #[error("unsupported SMARTS {smarts}: {source}")]
    UnsupportedSmarts {
        /// The offending pattern.
        smarts: String,
        /// Matcher error.
        source: SmartsMatchError,
    },
    /// A custom substructure set repeats a key id.
    #[error("duplicate substructure key id: {0}")]
    DuplicateKey(String),
    /// No fingerprint version has this name.
    #[error("unknown fingerprint version: {0}")]
    UnknownVersion(String),
}

impl From<SmilesErrorWithSpan> for Error {
    fn from(error: SmilesErrorWithSpan) -> Self {
        Self::InvalidSmiles(error)
    }
}
