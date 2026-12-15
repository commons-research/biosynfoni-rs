//! Substructure detection and the Biosynfoni count fingerprint.

use std::borrow::Cow;
use std::collections::BTreeMap;
use std::sync::LazyLock;

use smarts_rs::{CompiledQuery, QueryMol};

use crate::Error;
use crate::molecule::Molecule;
use crate::substructures::{Rgb, Substructure};
use crate::version::Version;

/// Matches kept per substructure, mirroring the `maxMatches` default of
/// RDKit's `GetSubstructMatches` used by the reference implementation.
pub const MAX_MATCHES_PER_SUBSTRUCTURE: usize = 1000;

/// Which overlap between matches is allowed.
///
/// Blocking keeps a match only if none of its atoms already belongs to an
/// accepted match, so the result depends on detection order.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub struct OverlapAllowance {
    /// Matches of different substructures may share atoms.
    pub intersub: bool,
    /// Matches of the same substructure may share atoms.
    pub intrasub: bool,
}

impl OverlapAllowance {
    /// All overlap allowed: the fingerprint counts every match.
    pub const ALL: Self = Self {
        intersub: true,
        intrasub: true,
    };
    /// No overlap: every atom is assigned to at most one match.
    pub const NONE: Self = Self {
        intersub: false,
        intrasub: false,
    };
}

impl Default for OverlapAllowance {
    fn default() -> Self {
        Self::ALL
    }
}

/// One substructure key of a [`SubstructureSet`]: an id, a SMARTS pattern and a
/// highlight colour.
///
/// Catalogue keys, built from a [`Version`], borrow their id, SMARTS and
/// [`Substructure`] catalogue entry; custom keys own their id and SMARTS and
/// have no catalogue entry.
#[derive(Debug, Clone)]
pub struct SubstructureKey {
    id: Cow<'static, str>,
    smarts: Cow<'static, str>,
    entry: Option<&'static Substructure>,
}

/// Keys are equal when id, SMARTS and catalogue entry (by identity) agree.
impl PartialEq for SubstructureKey {
    fn eq(&self, other: &Self) -> bool {
        self.id == other.id
            && self.smarts == other.smarts
            && match (self.entry, other.entry) {
                (Some(a), Some(b)) => std::ptr::eq(a, b),
                (None, None) => true,
                _ => false,
            }
    }
}

impl Eq for SubstructureKey {}

impl SubstructureKey {
    fn catalogue(entry: &'static Substructure) -> Self {
        Self {
            id: Cow::Borrowed(entry.id),
            smarts: Cow::Borrowed(entry.smarts),
            entry: Some(entry),
        }
    }

    fn custom(id: &str, smarts: &str) -> Self {
        Self {
            id: Cow::Owned(id.to_owned()),
            smarts: Cow::Owned(smarts.to_owned()),
            entry: None,
        }
    }

    /// Unique identifier within its set.
    #[must_use]
    pub fn id(&self) -> &str {
        &self.id
    }

    /// SMARTS pattern.
    #[must_use]
    pub fn smarts(&self) -> &str {
        &self.smarts
    }

    /// Highlight colour: the pathway colour of a catalogue key, grey for a custom key.
    #[must_use]
    pub fn colour(&self) -> Rgb {
        self.entry.map_or(Rgb::GREY, Substructure::colour)
    }

    /// The catalogue entry of a catalogue key; `None` for a custom key.
    #[must_use]
    pub fn substructure(&self) -> Option<&'static Substructure> {
        self.entry
    }
}

/// Compiled substructure keys, in detection order.
///
/// Compile once and reuse across molecules.
#[derive(Debug, Clone)]
pub struct SubstructureSet {
    keys: Vec<SubstructureKey>,
    queries: Vec<CompiledQuery>,
}

fn compile(smarts: &str) -> Result<CompiledQuery, Error> {
    let query = smarts
        .parse::<QueryMol>()
        .map_err(|source| Error::InvalidSmarts {
            smarts: smarts.to_owned(),
            source,
        })?;
    CompiledQuery::new(query).map_err(|source| Error::UnsupportedSmarts {
        smarts: smarts.to_owned(),
        source,
    })
}

static DEFAULT_SET: LazyLock<SubstructureSet> = LazyLock::new(|| {
    SubstructureSet::for_version(Version::default())
        .expect("default version SMARTS compile with smarts-rs")
});

impl SubstructureSet {
    /// Compiles the catalogue keys of `version`, in the version's order.
    ///
    /// # Errors
    /// [`Error::InvalidSmarts`] or [`Error::UnsupportedSmarts`] when smarts-rs
    /// rejects a key.
    pub fn for_version(version: Version) -> Result<Self, Error> {
        // Catalogue ids are unique, so no duplicate check is needed.
        let keys: Vec<SubstructureKey> = version
            .substructures()
            .map(SubstructureKey::catalogue)
            .collect();
        let queries = keys
            .iter()
            .map(|key| compile(key.smarts()))
            .collect::<Result<_, _>>()?;
        Ok(Self { keys, queries })
    }

    /// Compiles the default version ([`Version::Full1103`]) once per process.
    #[must_use]
    pub fn default_version() -> &'static Self {
        &DEFAULT_SET
    }

    /// Compiles custom `(id, SMARTS)` pairs, in detection order.
    ///
    /// # Errors
    /// [`Error::DuplicateKey`] when an id repeats,
    /// [`Error::InvalidSmarts`] when a pattern does not parse,
    /// [`Error::UnsupportedSmarts`] when smarts-rs cannot match it.
    pub fn from_keys<I, A, B>(keys: I) -> Result<Self, Error>
    where
        I: IntoIterator<Item = (A, B)>,
        A: AsRef<str>,
        B: AsRef<str>,
    {
        let mut set = Self {
            keys: Vec::new(),
            queries: Vec::new(),
        };
        for (id, smarts) in keys {
            let (id, smarts) = (id.as_ref(), smarts.as_ref());
            if set.keys.iter().any(|key| key.id() == id) {
                return Err(Error::DuplicateKey(id.to_owned()));
            }
            set.queries.push(compile(smarts)?);
            set.keys.push(SubstructureKey::custom(id, smarts));
        }
        Ok(set)
    }

    /// The substructure keys, in detection order.
    #[must_use]
    pub fn keys(&self) -> &[SubstructureKey] {
        &self.keys
    }

    /// Number of substructure keys, i.e. the fingerprint length.
    #[must_use]
    pub fn len(&self) -> usize {
        self.queries.len()
    }

    /// Whether the set has no substructure keys.
    #[must_use]
    pub fn is_empty(&self) -> bool {
        self.queries.is_empty()
    }

    /// Count fingerprint with all overlap allowed.
    ///
    /// Equal to `self.biosynfoni(target, OverlapAllowance::ALL).fingerprint()`
    /// without materialising the matches.
    #[must_use]
    pub fn fingerprint(&self, molecule: &Molecule) -> Vec<usize> {
        self.queries
            .iter()
            .map(|query| {
                query
                    .match_count(molecule.prepared())
                    .min(MAX_MATCHES_PER_SUBSTRUCTURE)
            })
            .collect()
    }

    /// Detects every substructure in `molecule` and filters the matches by `overlap`.
    #[must_use]
    pub fn biosynfoni<'a>(
        &'a self,
        molecule: &'a Molecule,
        overlap: OverlapAllowance,
    ) -> Biosynfoni<'a> {
        let mut matches: Vec<Vec<Box<[usize]>>> = self
            .queries
            .iter()
            .map(|query| {
                let mut sub_matches = query.substructure_matches(molecule.prepared()).into_vec();
                // Match order decides which matches survive overlap blocking
                // and truncation. smarts-rs keeps the lexicographically
                // smallest mapping per atom set; sorting by it approximates
                // RDKit's VF2 discovery order, which follows bond order and
                // can break ties differently.
                sub_matches.sort_unstable();
                sub_matches.truncate(MAX_MATCHES_PER_SUBSTRUCTURE);
                sub_matches
            })
            .collect();
        filter_overlap(&mut matches, molecule.atom_count(), overlap);
        Biosynfoni {
            set: self,
            molecule,
            matches,
        }
    }
}

/// Count fingerprint of a SMILES string with the default version and all
/// overlap allowed: the setting used for biosynthetic class prediction.
///
/// # Errors
/// [`Error::InvalidSmiles`] when smiles-rs rejects `smiles`.
pub fn fingerprint(smiles: &str) -> Result<Vec<usize>, Error> {
    let molecule = smiles.parse::<Molecule>()?;
    Ok(SubstructureSet::default_version().fingerprint(&molecule))
}

/// Substructure matches of one molecule, borrowing the [`SubstructureSet`] and
/// the [`Molecule`] that produced them. Positional outputs follow the set's key order.
#[derive(Debug, Clone)]
pub struct Biosynfoni<'a> {
    set: &'a SubstructureSet,
    molecule: &'a Molecule,
    matches: Vec<Vec<Box<[usize]>>>,
}

/// Results are equal when their sets have equal keys and every match agrees.
impl PartialEq for Biosynfoni<'_> {
    fn eq(&self, other: &Self) -> bool {
        (std::ptr::eq(self.set, other.set) || self.set.keys == other.set.keys)
            && self.molecule.atom_count() == other.molecule.atom_count()
            && self.matches == other.matches
    }
}

impl Eq for Biosynfoni<'_> {}

impl<'a> Biosynfoni<'a> {
    /// Per substructure key, the accepted matches as target atom ids in query atom order.
    #[must_use]
    pub fn matches(&self) -> &[Vec<Box<[usize]>>] {
        &self.matches
    }

    /// Each substructure key with its accepted matches, in detection order.
    pub fn iter(&self) -> impl ExactSizeIterator<Item = (&'a SubstructureKey, &[Box<[usize]>])> {
        self.set
            .keys
            .iter()
            .zip(self.matches.iter().map(Vec::as_slice))
    }

    /// The accepted matches of the key with this `id`; `None` for an unknown id.
    #[must_use]
    pub fn matches_for(&self, id: &str) -> Option<&[Box<[usize]>]> {
        self.iter()
            .find_map(|(key, matches)| (key.id() == id).then_some(matches))
    }

    /// Count fingerprint: number of accepted matches per substructure key.
    #[must_use]
    pub fn fingerprint(&self) -> Vec<usize> {
        self.matches.iter().map(Vec::len).collect()
    }

    /// Fraction of the molecule's atoms covered by at least one match.
    #[must_use]
    pub fn coverage(&self) -> f64 {
        self.covered_atoms(self.matches.iter().flatten())
    }

    /// Per substructure key, the fraction of atoms it covers.
    #[must_use]
    pub fn coverage_per_substructure(&self) -> Vec<f64> {
        self.matches
            .iter()
            .map(|sub_matches| self.covered_atoms(sub_matches.iter()))
            .collect()
    }

    fn covered_atoms<'m>(&self, matches: impl Iterator<Item = &'m Box<[usize]>>) -> f64 {
        let mut covered = vec![false; self.molecule.atom_count()];
        for &atom in matches.flat_map(|m| m.iter()) {
            covered[atom] = true;
        }
        let count = covered.iter().filter(|&&c| c).count();
        count as f64 / self.molecule.atom_count() as f64
    }

    /// Atoms and bonds of the accepted matches, coloured per substructure key.
    ///
    /// A bond is highlighted when both its atoms lie in the same match. When
    /// matches overlap, the later substructure key's colour wins. Colours
    /// come from [`SubstructureKey::colour`].
    #[must_use]
    pub fn highlight_mapping(&self) -> HighlightMapping {
        let smiles = self.molecule.smiles();
        let mut mapping = HighlightMapping::default();
        for (key, sub_matches) in self.iter() {
            let colour = key.colour();
            for sub_match in sub_matches {
                for &atom in sub_match {
                    mapping.atoms.insert(atom, colour);
                    for edge in smiles.edges_for_node(atom) {
                        let [a, b] = edge.endpoints();
                        let other = if a == atom { b } else { a };
                        if atom < other && sub_match.contains(&other) {
                            mapping.bonds.insert((atom, other), colour);
                        }
                    }
                }
            }
        }
        mapping
    }
}

/// Highlight colours of atoms and bonds, keyed by atom id and by `(lower, higher)` atom id pair.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct HighlightMapping {
    /// Highlighted atoms.
    pub atoms: BTreeMap<usize, Rgb>,
    /// Highlighted bonds.
    pub bonds: BTreeMap<(usize, usize), Rgb>,
}

/// Highlight mapping of the default version with no overlap allowed, each key
/// coloured by [`Substructure::colour`](crate::Substructure::colour).
#[must_use]
pub fn highlight_mapping(molecule: &Molecule) -> HighlightMapping {
    SubstructureSet::default_version()
        .biosynfoni(molecule, OverlapAllowance::NONE)
        .highlight_mapping()
}

/// Greedy overlap filtering in detection order. Within one key, earlier
/// matches win; across keys, earlier keys win. Intra-key filtering runs before
/// inter-key filtering.
fn filter_overlap(matches: &mut [Vec<Box<[usize]>>], atom_count: usize, overlap: OverlapAllowance) {
    if overlap == OverlapAllowance::ALL {
        return;
    }
    let mut claimed_by_previous = vec![false; atom_count];
    let mut claimed_by_current = vec![false; atom_count];
    for sub_matches in matches {
        if !overlap.intrasub {
            claimed_by_current.fill(false);
            sub_matches.retain(|sub_match| claim(&mut claimed_by_current, sub_match));
        }
        if !overlap.intersub {
            sub_matches.retain(|sub_match| !sub_match.iter().any(|&a| claimed_by_previous[a]));
            for &atom in sub_matches.iter().flat_map(|m| m.iter()) {
                claimed_by_previous[atom] = true;
            }
        }
    }
}

/// Claims the atoms of `sub_match` unless one is already claimed.
fn claim(claimed: &mut [bool], sub_match: &[usize]) -> bool {
    if sub_match.iter().any(|&atom| claimed[atom]) {
        return false;
    }
    for &atom in sub_match {
        claimed[atom] = true;
    }
    true
}

#[cfg(test)]
mod tests {
    use super::*;

    fn matches(sets: &[&[&[usize]]]) -> Vec<Vec<Box<[usize]>>> {
        sets.iter()
            .map(|sub| sub.iter().map(|m| m.to_vec().into_boxed_slice()).collect())
            .collect()
    }

    #[test]
    fn intrasub_blocking_is_greedy_within_one_key() {
        // CCCC ethyl matches: 0-1, 1-2, 2-3 -> greedy keeps 0-1 and 2-3.
        let mut m = matches(&[&[&[0, 1], &[1, 2], &[2, 3]], &[&[1, 2]]]);
        let overlap = OverlapAllowance {
            intersub: true,
            intrasub: false,
        };
        filter_overlap(&mut m, 4, overlap);
        assert_eq!(m, matches(&[&[&[0, 1], &[2, 3]], &[&[1, 2]]]));
    }

    #[test]
    fn intersub_blocking_runs_after_intrasub_filtering() {
        // Key 0 claims 0-1-2. Key 1: intrasub keeps [2,3] and drops [3,4];
        // intersub then drops [2,3], and [3,4] stays dropped.
        let mut m = matches(&[&[&[0, 1, 2]], &[&[2, 3], &[3, 4]], &[&[4, 5]]]);
        filter_overlap(&mut m, 6, OverlapAllowance::NONE);
        assert_eq!(m, matches(&[&[&[0, 1, 2]], &[], &[&[4, 5]]]));
    }

    #[test]
    fn highlights_matched_atoms_and_bonds_within_a_match() {
        // Acetyl [#6]~[#6]~[#8] claims every atom of ethanol before ethyl and hydroxyl.
        let mapping = highlight_mapping(&"CCO".parse().unwrap());
        let acetate = crate::Pathway::Acetate.colour();
        assert_eq!(
            mapping.atoms,
            BTreeMap::from([(0, acetate), (1, acetate), (2, acetate)])
        );
        assert_eq!(
            mapping.bonds,
            BTreeMap::from([((0, 1), acetate), ((1, 2), acetate)])
        );
    }

    #[test]
    fn every_catalogued_version_compiles() {
        for version in Version::ALL {
            let set = SubstructureSet::for_version(version)
                .unwrap_or_else(|error| panic!("{version}: {error}"));
            assert_eq!(set.len(), version.substructure_ids().len());
        }
    }
}
