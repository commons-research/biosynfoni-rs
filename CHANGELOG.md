# Changelog

## 0.4.0

### Changed (breaking)

- **Fingerprints are computed on the canonical tautomer by default.** Molecule preparation now converts each molecule to its canonical tautomer after folding explicit hydrogens, so tautomers of one molecule give one Fingerprint. This release ships the amide and imidic acid transform (RDKit's `1,3 heteroatom H shift`): a peptide written with imidic acids (`N=C(O)`) is fingerprinted as the amide (`NC(=O)`), which removes the spurious `o_hydroxyl_1` hydroxyls and restores `allstnd_aminos`, `nonstnd_aminos` and `o_ether_1` counts for those molecules. The 1,3 prototropic transforms follow: keto/enol and thioketone/enethiol (`CC(O)=C` is fingerprinted as `CC(C)=O`), imine/enamine (`C=CNC` as `CC=NC`), thioamide/imidothioic acid, aromatic lactam/lactim (2-hydroxypyridine as 2-pyridone, uracil, guanine). Fingerprints of molecules without mobile hydrogens are unchanged. **Do not mix 0.3 and 0.4 Fingerprints of the same collection unless normalisation is off.**
- `SubstructureSet::fingerprints` and `SubstructureSet::fingerprints_with_coverage` take a `TautomerNormalisation` argument.
- `Molecule::new`, `Molecule::from`, `str::parse::<Molecule>()` and `biosynfoni_rs::fingerprint` normalise. Atom ids in matches and highlight mappings still index `Molecule::smiles()`; heavy atoms keep their positions, and Coverage is computed on the normalised molecule.

### Added

- `TautomerNormalisation::{Canonical, Off}`: `Off` keeps the tautomer as written, reproducing the reference implementation.
- `Molecule::with_normalisation` and `Molecule::parse` choose the mode per molecule.
- CLI flag `--no-tautomer-normalisation` (positional SMILES and tables).
- Enumeration is bounded at 1,000 tautomers and 1,000 transforms per region of mobile hydrogens; a capped search returns the best tautomer found so far, improved by single shifts that raise its score, deterministically.

### Tests

- The RDKit parity tests run with normalisation off.
