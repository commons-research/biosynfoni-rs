# Changelog

## 0.4.1

### Changed

- Tautomer normalisation and hydrogen folding come from [tautome-rs](https://github.com/commons-research/tautome-rs), which holds the search this crate carried, so every program that needs a canonical tautomer applies the same rule.
- `Molecule::smiles()` keeps the stereochemistry of atoms and double bonds the chosen tautomer leaves unchanged, and is written in its perceived aromatic form. Substructure keys do not read either, so Fingerprints are unchanged by this.
- A search that reaches its caps is repeated until it keeps the tautomer it returns, so normalising a normalised molecule changes nothing. This changes the canonical tautomer of a few capped molecules, such as some porphyrins and lantibiotics.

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
- Enumeration is bounded at 1,000 tautomers and 1,000 transforms per region of mobile hydrogens; a capped search returns the best tautomer found so far, improved by a beam search over single shifts (64 states wide) that stops when no state enters the beam or after 100,000 shifts per region, deterministically. The search runs in two stages, the heteroatom 1,3 shift (amide and imidic acid) first and every rule after it, so that the forms of a molecule that differ by that shift (a peptide written as imidic acids or as amides) start the second stage from one tautomer and end in one.

### Known limitations

- Charge and protonation states are not tautomers and are not standardised. Nine of the ten LOTUS `d_indoleC2N_12` conflict groups (for example `GUWPRYQDNUTDDR`) pair a neutral molecule with its protonated cation (`[N+]` and `[nH]`) and keep different Fingerprints; the tenth, `ABXHGHKISIEEEJ`, converges because its neutral indolenine form shifts to the aromatic indole.
- Charge hopping is not a tautomer shift either. Normalisation can move hydrogens in a neutral member of a LOTUS group that it cannot move in a zwitterionic one, so Fingerprints that agreed with normalisation off can differ with it on (the quinone diazonium `MMPWFGWAKNXPLJ` and `PNIOKHKXUGHMAV`, the neutral and zwitterionic tetracycline `NWXMGUDVXFXRIG`, the flavylium cations `JXHSTLRCBJYSKK` and `MFHMTMFSFNMTFQ`). The ignored LOTUS test lists these residual groups (36 of 151,885 groups with normalisation on, against 91 with it off).
- Where tautomers score equally (the NH of an azole, an amidine) RDKit picks by its own canonical SMILES, which is not reproduced: the choice is deterministic and input-independent but may be the other form than RDKit's. Scores always agree.

### Tests

- The RDKit parity tests run with normalisation off.
- An ignored test (`tests/lotus.rs`, `BIOSYNFONI_LOTUS_CSV`) fingerprints every LOTUS 2D group with normalisation on and fails on tautomer conflicts; a benchmark (`cargo bench --bench normalisation`) times 100,000 fingerprints with it on and off. See the README.
