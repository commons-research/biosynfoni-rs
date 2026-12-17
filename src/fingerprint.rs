//! Substructure detection and the Biosynfoni count fingerprint.

use std::borrow::Cow;
use std::collections::BTreeMap;
use std::sync::LazyLock;

use rayon::prelude::*;
use smarts_rs::{CompiledQuery, QueryMol};

use crate::Error;
use crate::molecule::{Molecule, TautomerNormalisation};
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

    /// Fingerprints of many SMILES strings, computed in parallel with rayon.
    ///
    /// Results are in input order, one per SMILES; a string smiles-rs rejects
    /// gives [`Error::InvalidSmiles`] at its index. Each molecule is prepared
    /// as `normalisation` says. When all overlap is allowed the matches are
    /// only counted, not materialised.
    #[must_use]
    pub fn fingerprints<S: AsRef<str> + Sync>(
        &self,
        smiles: &[S],
        overlap: OverlapAllowance,
        normalisation: TautomerNormalisation,
    ) -> Vec<Result<Vec<usize>, Error>> {
        Self::par_parse(smiles, normalisation, |molecule| {
            if overlap == OverlapAllowance::ALL {
                self.fingerprint(molecule)
            } else {
                self.biosynfoni(molecule, overlap).fingerprint()
            }
        })
    }

    /// Like [`fingerprints`](Self::fingerprints), also returning each molecule's Coverage.
    #[must_use]
    pub fn fingerprints_with_coverage<S: AsRef<str> + Sync>(
        &self,
        smiles: &[S],
        overlap: OverlapAllowance,
        normalisation: TautomerNormalisation,
    ) -> Vec<Result<(Vec<usize>, f64), Error>> {
        Self::par_parse(smiles, normalisation, |molecule| {
            let result = self.biosynfoni(molecule, overlap);
            (result.fingerprint(), result.coverage())
        })
    }

    /// Parses every SMILES in parallel and maps each molecule with `f`, in input order.
    fn par_parse<S: AsRef<str> + Sync, T: Send>(
        smiles: &[S],
        normalisation: TautomerNormalisation,
        f: impl Fn(&Molecule) -> T + Sync,
    ) -> Vec<Result<T, Error>> {
        smiles
            .par_iter()
            .map(|smiles| Ok(f(&Molecule::parse(smiles.as_ref(), normalisation)?)))
            .collect()
    }

    /// Number of atoms of the key's compiled query: the stride of its flat matches.
    fn stride(&self, key_index: usize) -> usize {
        self.queries[key_index].query().atoms().len()
    }

    /// Detects every substructure in `molecule` and filters the matches by `overlap`.
    #[must_use]
    pub fn biosynfoni<'input>(
        &'input self,
        molecule: &'input Molecule,
        overlap: OverlapAllowance,
    ) -> Biosynfoni<'input> {
        let mut matches: Vec<Vec<usize>> = self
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
                sub_matches.concat()
            })
            .collect();
        filter_overlap(
            &mut matches,
            (0..self.len()).map(|index| self.stride(index)),
            molecule.atom_count(),
            overlap,
        );
        Biosynfoni {
            set: self,
            molecule,
            matches,
        }
    }
}

/// Count fingerprint of a SMILES string with the default version and all
/// overlap allowed: the setting used for biosynthetic class prediction. The
/// molecule is converted to its canonical tautomer first, as
/// [`TautomerNormalisation::Canonical`] does.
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
pub struct Biosynfoni<'input> {
    set: &'input SubstructureSet,
    molecule: &'input Molecule,
    /// Per key, the accepted matches back to back, each as long as the key's query.
    matches: Vec<Vec<usize>>,
}

/// Borrowed view of the accepted matches of one substructure key.
///
/// Each match is a slice of target atom ids in query atom order.
#[derive(Debug, Clone, Copy)]
pub struct Matches<'a> {
    atoms: &'a [usize],
    stride: usize,
}

impl<'a> Matches<'a> {
    fn new(atoms: &'a [usize], stride: usize) -> Self {
        Self { atoms, stride }
    }

    /// Number of accepted matches.
    #[must_use]
    pub fn len(&self) -> usize {
        self.atoms.len().checked_div(self.stride).unwrap_or(0)
    }

    /// Whether there are no accepted matches.
    #[must_use]
    pub fn is_empty(&self) -> bool {
        self.atoms.is_empty()
    }

    /// The atom ids of the `index`-th match; `None` past the end.
    #[must_use]
    pub fn get(&self, index: usize) -> Option<&'a [usize]> {
        if self.stride == 0 {
            return None;
        }
        let start = index.checked_mul(self.stride)?;
        self.atoms.get(start..start.checked_add(self.stride)?)
    }

    /// Every match, in order.
    pub fn iter(&self) -> MatchesIter<'a> {
        // A zero stride only occurs with an empty buffer, which yields nothing.
        MatchesIter(self.atoms.chunks_exact(self.stride.max(1)))
    }
}

/// Iterator over the matches of a [`Matches`] view.
#[derive(Debug, Clone)]
pub struct MatchesIter<'a>(std::slice::ChunksExact<'a, usize>);

impl<'a> Iterator for MatchesIter<'a> {
    type Item = &'a [usize];

    fn next(&mut self) -> Option<Self::Item> {
        self.0.next()
    }

    fn size_hint(&self) -> (usize, Option<usize>) {
        self.0.size_hint()
    }
}

impl DoubleEndedIterator for MatchesIter<'_> {
    fn next_back(&mut self) -> Option<Self::Item> {
        self.0.next_back()
    }
}

impl ExactSizeIterator for MatchesIter<'_> {}

impl std::iter::FusedIterator for MatchesIter<'_> {}

impl<'a> IntoIterator for Matches<'a> {
    type Item = &'a [usize];
    type IntoIter = MatchesIter<'a>;

    fn into_iter(self) -> Self::IntoIter {
        self.iter()
    }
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

impl<'input> Biosynfoni<'input> {
    /// Each substructure key with its accepted matches, in detection order.
    pub fn iter(&self) -> impl ExactSizeIterator<Item = (&'input SubstructureKey, Matches<'_>)> {
        self.set
            .keys
            .iter()
            .zip(&self.matches)
            .enumerate()
            .map(|(index, (key, atoms))| (key, Matches::new(atoms, self.set.stride(index))))
    }

    /// The accepted matches of the key with this `id`; `None` for an unknown id.
    #[must_use]
    pub fn matches_for(&self, id: &str) -> Option<Matches<'_>> {
        self.iter()
            .find_map(|(key, matches)| (key.id() == id).then_some(matches))
    }

    /// Count fingerprint: number of accepted matches per substructure key.
    #[must_use]
    pub fn fingerprint(&self) -> Vec<usize> {
        self.iter().map(|(_, matches)| matches.len()).collect()
    }

    /// Fraction of the molecule's atoms covered by at least one match.
    #[must_use]
    pub fn coverage(&self) -> f64 {
        let mut covered = vec![false; self.molecule.atom_count()];
        mark_covered(&mut covered, self.matches.iter().flatten());
        self.covered_fraction(&covered)
    }

    /// Per substructure key, the fraction of atoms it covers.
    #[must_use]
    pub fn coverage_per_substructure(&self) -> Vec<f64> {
        let mut covered = vec![false; self.molecule.atom_count()];
        self.matches
            .iter()
            .map(|atoms| {
                covered.fill(false);
                mark_covered(&mut covered, atoms);
                self.covered_fraction(&covered)
            })
            .collect()
    }

    fn covered_fraction(&self, covered: &[bool]) -> f64 {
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

/// Greedy overlap filtering in detection order over flat per-key buffers,
/// where `strides` gives each key's match length. Within one key, earlier
/// matches win; across keys, earlier keys win. Intra-key filtering runs before
/// inter-key filtering.
fn filter_overlap(
    matches: &mut [Vec<usize>],
    strides: impl IntoIterator<Item = usize>,
    atom_count: usize,
    overlap: OverlapAllowance,
) {
    if overlap == OverlapAllowance::ALL {
        return;
    }
    let mut claimed_by_previous = vec![false; atom_count];
    let mut claimed_by_current = vec![false; atom_count];
    for (atoms, stride) in matches.iter_mut().zip(strides) {
        debug_assert!(stride > 0, "compiled queries have at least one atom");
        if !overlap.intrasub {
            claimed_by_current.fill(false);
            retain_matches(atoms, stride, |m| claim(&mut claimed_by_current, m));
        }
        if !overlap.intersub {
            retain_matches(atoms, stride, |m| {
                !m.iter().any(|&a| claimed_by_previous[a])
            });
            for &atom in atoms.iter() {
                claimed_by_previous[atom] = true;
            }
        }
    }
}

/// Keeps the `stride`-sized matches for which `keep` holds, in order, compacting in place.
fn retain_matches(atoms: &mut Vec<usize>, stride: usize, mut keep: impl FnMut(&[usize]) -> bool) {
    let mut write = 0;
    for read in (0..atoms.len()).step_by(stride) {
        if keep(&atoms[read..read + stride]) {
            atoms.copy_within(read..read + stride, write);
            write += stride;
        }
    }
    atoms.truncate(write);
}

/// Sets `covered` for every atom id yielded by `atoms`.
fn mark_covered<'x>(covered: &mut [bool], atoms: impl IntoIterator<Item = &'x usize>) {
    for &atom in atoms {
        covered[atom] = true;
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

    #[test]
    fn zero_stride_view_is_empty() {
        let view = Matches::new(&[], 0);
        assert_eq!(view.len(), 0);
        assert!(view.is_empty());
        assert_eq!(view.get(0), None);
        assert_eq!(view.iter().count(), 0);
    }

    #[test]
    fn intrasub_blocking_is_greedy_within_one_key() {
        // Key 0 (stride 2): 0-1, 1-2, 2-3 -> greedy keeps 0-1 and 2-3.
        let mut m = vec![vec![0, 1, 1, 2, 2, 3], vec![1, 2]];
        let overlap = OverlapAllowance {
            intersub: true,
            intrasub: false,
        };
        filter_overlap(&mut m, [2, 2], 4, overlap);
        assert_eq!(m, [vec![0, 1, 2, 3], vec![1, 2]]);
    }

    #[test]
    fn intersub_blocking_runs_after_intrasub_filtering() {
        // Key 0 claims 0-1-2. Key 1: intrasub keeps [2,3] and drops [3,4];
        // intersub then drops [2,3], and [3,4] stays dropped.
        let mut m = vec![vec![0, 1, 2], vec![2, 3, 3, 4], vec![4, 5]];
        filter_overlap(&mut m, [3, 2, 2], 6, OverlapAllowance::NONE);
        assert_eq!(m, [vec![0, 1, 2], vec![], vec![4, 5]]);
    }

    #[test]
    fn intersub_blocking_alone_keeps_overlap_within_a_key() {
        let mut m = vec![vec![0, 1], vec![1, 2, 2, 3, 3, 4]];
        let overlap = OverlapAllowance {
            intersub: false,
            intrasub: true,
        };
        filter_overlap(&mut m, [2, 2], 5, overlap);
        assert_eq!(m, [vec![0, 1], vec![2, 3, 3, 4]]);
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
