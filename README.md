# biosynfoni-rs

Rust port of [Biosynfoni](https://github.com/lucinamay/biosynfoni), a biosynformatic count
fingerprint for natural product research. Each position counts matches of one substructure
key: a biosynthetic building block, sugar, coenzyme, amino acid, heteroatom group or carbon ring.

SMILES parsing uses [smiles-rs](https://github.com/earth-metabolome-initiative/smiles-rs);
SMARTS parsing and matching use [smarts-rs](https://github.com/earth-metabolome-initiative/smarts-rs).

## Installation

```sh
cargo install --path .
```

This installs the `biosynfoni` command. To run from the checkout without installing, put the CLI arguments after `--` and leave out the binary name:

```sh
cargo run --release -- molecules.csv -o fps.csv
```

## Library usage

Fingerprint with the default version (`full_1103`, 39 keys), all overlap allowed:

```rust
let fp = biosynfoni_rs::fingerprint("CC(=O)CC=O")?;
assert_eq!(fp.len(), 39);
# Ok::<(), biosynfoni_rs::Error>(())
```

Molecules are converted to their canonical tautomer before detection, so a peptide written as an
imidic acid (`N=C(O)`) gets the Fingerprint of its amide form (`NC(=O)`). Pass
`TautomerNormalisation::Off` to keep the tautomer as written, which is what the reference
implementation (and the RDKit parity tests) do:

```rust
use biosynfoni_rs::{Molecule, SubstructureSet, TautomerNormalisation};

let set = SubstructureSet::default_version();
let amide = biosynfoni_rs::fingerprint("CC(N)=O")?;
assert_eq!(biosynfoni_rs::fingerprint("CC(=N)O")?, amide);

let as_written = Molecule::parse("CC(=N)O", TautomerNormalisation::Off)?;
assert_ne!(set.fingerprint(&as_written), amide);
# Ok::<(), biosynfoni_rs::Error>(())
```

Choose a version and block overlapping matches; inspect matches and coverage:

```rust
use biosynfoni_rs::{Molecule, OverlapAllowance, SubstructureSet, Version};

let set = SubstructureSet::for_version(Version::Regular1008)?;
let molecule: Molecule = "CC(=O)CC=O".parse()?;
let result = set.biosynfoni(&molecule, OverlapAllowance::NONE);

assert_eq!(result.fingerprint().len(), set.len());
assert_eq!(result.coverage(), 1.0);
for (key, matches) in result.iter() {
    for atoms in matches {
        println!("{}: atoms {atoms:?}", key.id());
    }
}
# Ok::<(), biosynfoni_rs::Error>(())
```

Fingerprints of many SMILES at once, in parallel and in input order; a SMILES that does not parse gives an error at its index. The batch functions take the same tautomer option as `Molecule`:

```rust
use biosynfoni_rs::{OverlapAllowance, SubstructureSet, TautomerNormalisation};

let set = SubstructureSet::default_version();
let smiles = ["CC(=O)CC=O", "not a smiles", "C1CCCCC1"];
let results = set.fingerprints(&smiles, OverlapAllowance::ALL, TautomerNormalisation::Canonical);
assert_eq!(results[0].as_ref().unwrap()[17], 3);
assert!(results[1].is_err());
assert_eq!(results[2].as_ref().unwrap()[19], 6);

let with_coverage =
    set.fingerprints_with_coverage(&smiles, OverlapAllowance::NONE, TautomerNormalisation::Canonical);
assert_eq!(with_coverage[0].as_ref().unwrap().1, 1.0);
```

Pathway-coloured atom and bond highlights, keyed by atom index of `Molecule::smiles()`:

```rust
use biosynfoni_rs::Molecule;

let molecule: Molecule = "CCO".parse()?;
let mapping = biosynfoni_rs::highlight_mapping(&molecule);
assert!(!mapping.atoms.is_empty());
# Ok::<(), biosynfoni_rs::Error>(())
```

Similarity between count fingerprints:

```rust
use biosynfoni_rs::similarity::{cosine, count_tanimoto};

let a = biosynfoni_rs::fingerprint("CC(=O)CC=O")?;
let b = biosynfoni_rs::fingerprint("C1CCCCC1")?;
assert_eq!(count_tanimoto(&a, &a), Some(1.0));
assert!(cosine(&a, &b).is_some());
# Ok::<(), biosynfoni_rs::Error>(())
```

Custom substructure keys from `(id, SMARTS)` pairs, read back by key (duplicate ids are rejected):

```rust
use biosynfoni_rs::{Molecule, OverlapAllowance, SubstructureSet};

let set = SubstructureSet::from_keys([("carbon", "[#6]"), ("oxygen", "[#8]")])?;
let molecule: Molecule = "CCO".parse()?;
assert_eq!(set.fingerprint(&molecule), vec![2, 1]);

let result = set.biosynfoni(&molecule, OverlapAllowance::ALL);
assert_eq!(result.matches_for("oxygen").map(|m| m.len()), Some(1));
assert_eq!(result.matches_for("oxygen").and_then(|m| m.get(0)), Some(&[2][..]));
assert!(result.matches_for("nitrogen").is_none());
# Ok::<(), biosynfoni_rs::Error>(())
```

## Tautomer normalisation

Since 0.4 every molecule is converted to its canonical tautomer before detection, so a Fingerprint depends on the molecule and not on where its SMILES writes mobile hydrogens. Without it, one peptide written as an imidic acid and as an amide gives different counts (`o_hydroxyl_1`, `allstnd_aminos`, `nonstnd_aminos`, `o_ether_1`). Fingerprints computed with 0.3 and earlier equal the 0.4 ones only for molecules without mobile hydrogens, or with normalisation off.

The tautomer is chosen as RDKit's `TautomerEnumerator` does: enumerate tautomers with the transform rules, score them (aromatic rings, C=O and other carbonyl-like groups, penalties for unusual forms), and keep the highest score, breaking ties by canonical SMILES. The rules include the 1,3 shift of RDKit's `1,3 heteroatom H shift` (amide and imidic acid, thioamide, lactam and lactim, amidine, azole NH), RDKit's keto/enol and imine/enamine 1,3 transforms, and its 1,5 to 1,11 shifts through conjugated systems (enol-imine and keto-enamine, hydroxypyridine and pyridone, hydroxypurine, phenol and its keto forms). Rules match a Kekulé structure of aromatic rings and aromaticity is perceived again after every shift, so aromatic SMARTS keys see the canonical tautomer. Charge and protonation states are not tautomers and are left as written. Heavy atoms keep their ids: normalisation moves hydrogens and bond orders only, atom ids in matches and highlight mappings index the prepared `Molecule`, and Coverage is computed on it. Stereochemistry is dropped, as it already is when explicit hydrogens are folded.

Enumeration is bounded at 1,000 tautomers and 1,000 transforms. A molecule is split into independent regions of atoms that exchange hydrogens, and each region is enumerated and scored on its own with those caps, so a peptide with dozens of imidic acid groups converges to its all-amide form wherever its SMILES starts. The search runs in two stages: first only the heteroatom 1,3 shift (amide and imidic acid), so that a peptide written as imidic acids and as amides reaches the same tautomer before the other rules are applied, then every rule. When a cap is hit the best tautomers found so far are improved by a beam search over single shifts (64 states wide) until none enters the beam or it has tried 100,000 shifts, deterministically. Molecules without a mobile-hydrogen site skip the search.

To reproduce the reference implementation, use `TautomerNormalisation::Off` in the library (`Molecule::parse`, `Molecule::with_normalisation`, and the batch functions) or `--no-tautomer-normalisation` on the command line.

### LOTUS check and throughput

With the LOTUS 260413 frozen metadata table (`260413_frozen_metadata.csv`, not in the repository) two ignored checks measure what normalisation does on real data. Both read the table from `BIOSYNFONI_LOTUS_CSV`.

```sh
export BIOSYNFONI_LOTUS_CSV=260413_frozen_metadata.csv

# Fingerprints every member of every 2D-connectivity group (InChIKey first block) with
# normalisation on, lists the groups that still hold different Fingerprints with their SMILES,
# and fails if one is a tautomer conflict. Takes about 4 minutes.
cargo test --release --test lotus -- --ignored --nocapture

# Fingerprints 100,000 evenly spaced `structure_smiles_2D` values with normalisation off and on,
# on every thread and on one thread (BIOSYNFONI_BENCH_MOLECULES changes the count).
cargo bench --bench normalisation
```

Of the 151,885 groups, 46,901 hold more than one structure. With normalisation off 91 of them (the table's `structure_smiles`, backslashes unescaped) have members with different Fingerprints, 56 of them tautomers of one molecule. With it on no group has a tautomer conflict. 36 groups keep different Fingerprints because their members are different charge or protonation states, a proton hopping between charged sites, or a valence form (`KFZWEFIJHQUPCM`), none of which is a tautomer; the test prints each of them with its SMILES and Fingerprints, to seed follow-up rules.

Fingerprinting 100,000 LOTUS molecules (Apple M2, 8 threads, parsing included, `cargo bench`):

| | normalisation off | normalisation on |
| --- | --- | --- |
| 8 threads | 26 s (261 µs/molecule) | 89 s (885 µs/molecule) |
| 1 thread | 118 s (1.18 ms/molecule) | 382 s (3.8 ms/molecule) |

Fingerprinting with normalisation on takes about 3.3 times as long as with it off, so a million molecules take about 15 minutes on eight threads. Most molecules are cheap (on 5,000 of them the median was 0.4 ms of normalisation on one thread, the 99th percentile 35 ms, the maximum 0.5 s); the cost is in the few percent of molecules whose region of mobile hydrogens is large, polyphenols with fused aromatic systems and peptide macrocycles, which reach the enumeration caps: the slowest 1% took 42% of the time and the slowest 5% 69%. Molecules without a mobile-hydrogen site skip the search.

### RDKit reference

`scripts/rdkit_reference.py` is the RDKit oracle for the tests; `uv` installs RDKit and the Python Biosynfoni package for it.

```sh
# Regenerate tests/rdkit_reference/mod.rs (add SMILES to add cases; none recomputes the existing ones)
uv run scripts/rdkit_reference.py parity

# RDKit's canonical tautomer, its score, the input's score and the enumeration status
uv run scripts/rdkit_reference.py tautomer 'CC(=N)O' 'Oc1ccccn1'
```

## CLI usage

```sh
# one molecule: prints the fingerprint
biosynfoni "CC(=O)CC=O"

# several molecules: saves MMDD_smiless_full_1103.bsf; invalid SMILES are reported on stderr
biosynfoni "CC(=O)CC=O" "C1CCCCC1"

# block all overlap, write coverages, custom output name and version
biosynfoni -l -a -c -v regular_1008 -o fps "CC(=O)CC=O" "C1CCCCC1"

# keep each molecule's tautomer as written (reference-implementation behaviour)
biosynfoni --no-tautomer-normalisation "CC(=N)O"

# SMILES with '.' must be marked explicitly
biosynfoni -r smiles "[Na+].[Cl-]"
```

A CSV table with a header and a `smiles` column is read when the path ends in `.csv` (or with `-r csv`). The output is the same table with one count column per Substructure key of the Version appended, named by key id, in the same row order. Rows whose SMILES fails to parse keep their fields with empty count cells and are logged to `biosynfoni.err`. The output goes to `-o` or to a dated default name such as `1216_molecules_full_1103.csv`:

```sh
biosynfoni molecules.csv
biosynfoni -v regular_1008 -l -o fps.csv molecules.csv
```

Run `biosynfoni --help` for all options. SMILES and CSV table input are supported (no SDF or InChI).
Wildcard atoms (`*`) are rejected.
