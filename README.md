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

Fingerprints of many SMILES at once, in parallel and in input order; a SMILES that does not parse gives an error at its index:

```rust
use biosynfoni_rs::{OverlapAllowance, SubstructureSet};

let set = SubstructureSet::default_version();
let smiles = ["CC(=O)CC=O", "not a smiles", "C1CCCCC1"];
let results = set.fingerprints(&smiles, OverlapAllowance::ALL);
assert_eq!(results[0].as_ref().unwrap()[17], 3);
assert!(results[1].is_err());
assert_eq!(results[2].as_ref().unwrap()[19], 6);

let with_coverage = set.fingerprints_with_coverage(&smiles, OverlapAllowance::NONE);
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

## CLI usage

```sh
# one molecule: prints the fingerprint
biosynfoni "CC(=O)CC=O"

# several molecules: saves MMDD_smiless_full_1103.bsf; invalid SMILES are reported on stderr
biosynfoni "CC(=O)CC=O" "C1CCCCC1"

# block all overlap, write coverages, custom output name and version
biosynfoni -l -a -c -v regular_1008 -o fps "CC(=O)CC=O" "C1CCCCC1"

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
