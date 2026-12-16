# Changelog

## 0.4.0

### Changed (breaking)

- **Fingerprints are computed on the canonical tautomer by default.** Molecule preparation now converts each molecule to its canonical tautomer after folding explicit hydrogens, so tautomers of one molecule give one Fingerprint. This release ships the amide and imidic acid transform (RDKit's `1,3 heteroatom H shift`): a peptide written with imidic acids (`N=C(O)`) is fingerprinted as the amide (`NC(=O)`), which removes the spurious `o_hydroxyl_1` hydroxyls and restores `allstnd_aminos`, `nonstnd_aminos` and `o_ether_1` counts for those molecules. The 1,3 prototropic transforms follow: keto/enol and thioketone/enethiol (`CC(O)=C` is fingerprinted as `CC(C)=O`), imine/enamine (`C=CNC` as `CC=NC`), thioamide/imidothioic acid, aromatic lactam/lactim (2-hydroxypyridine as 2-pyridone, uracil, guanine). Shifts over five atoms and more follow (RDKit's `1,5 (thio)keto/enol`, `1,5`/`1,7`/`1,9`/`1,11 aromatic heteroatom H shift` and `furanone` rows): 4-hydroxypyridine as 4-pyridone, azole and purine NH, phenol and its keto forms, enol-imine and keto-enamine. Fingerprints of molecules without mobile hydrogens are unchanged. **Do not mix 0.3 and 0.4 Fingerprints of the same collection unless normalisation is off.**
- `SubstructureSet::fingerprints` and `SubstructureSet::fingerprints_with_coverage` take a `TautomerNormalisation` argument.
- `Molecule::new`, `Molecule::from`, `str::parse::<Molecule>()` and `biosynfoni_rs::fingerprint` normalise. Atom ids in matches and highlight mappings still index `Molecule::smiles()`; heavy atoms keep their positions, and Coverage is computed on the normalised molecule.

### Added

- Aromatic systems: rules match a Kekulé structure of each aromatic system (any one of its structures, so the result does not depend on how the SMILES is written) and aromaticity is perceived again (RDKit's model) after every shift, so aromatic SMARTS keys see the canonical tautomer: `Oc1ccncc1` is fingerprinted as `O=c1cc[nH]cc1`, a Schiff base's keto-enamine as its phenol-imine. Regions that share a ring system are enumerated together.

- `TautomerNormalisation::{Canonical, Off}`: `Off` keeps the tautomer as written, reproducing the reference implementation.
- `Molecule::with_normalisation` and `Molecule::parse` choose the mode per molecule.
- CLI flag `--no-tautomer-normalisation` (positional SMILES and tables).
- Enumeration is bounded at 1,000 tautomers and 1,000 transforms per region of mobile hydrogens; a capped search returns the best tautomer found so far, improved by single shifts that raise its score, deterministically.

### Known limitations

- Charge and protonation states are not tautomers and are not standardised. Nine of the ten LOTUS `d_indoleC2N_12` conflict groups (for example `GUWPRYQDNUTDDR`) pair a neutral molecule with its protonated cation (`[N+]` and `[nH]`) and keep different Fingerprints; the tenth, `ABXHGHKISIEEEJ`, converges because its neutral indolenine form shifts to the aromatic indole.
- Where tautomers score equally (the NH of an azole, an amidine) RDKit picks by its own canonical SMILES, which is not reproduced: the choice is deterministic and input-independent but may be the other form than RDKit's. Scores always agree.

### Tests

- The RDKit parity tests run with normalisation off.
