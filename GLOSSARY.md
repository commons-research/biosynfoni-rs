# Biosynfoni

A biosynformatic count fingerprint for natural product research: each position counts the occurrences of one biosynthetically meaningful substructure in a molecule.

## Language

**Substructure key**:
One named pattern a **Fingerprint** counts, identified by a unique id. Either a **Catalogue** entry or a custom pattern supplied by the caller.
_Avoid_: bit, feature, pattern (alone)

**Catalogue**:
Every **Substructure key** Biosynfoni defines, annotated with **Pathway** and other biosynthetic metadata.
_Avoid_: library, database

**Version**:
A named, ordered selection of **Catalogue** keys. Its order is the **Detection order**.
_Avoid_: preset, profile

**Substructure set**:
An ordered list of **Substructure keys** ready for detection, built from a **Version** or from custom keys.
_Avoid_: query set, key set

**Detection order**:
The order of **Substructure keys** in a **Substructure set**; earlier keys claim atoms first when **Overlap** is blocked.

**Molecule preparation**:
Turning a parsed molecule into the **Molecule** that **Substructure keys** are detected in: folding removable explicit hydrogens, then **Tautomer normalisation**.

**Tautomer normalisation**:
Replacing a molecule by its **Canonical tautomer** during **Molecule preparation**, so a **Fingerprint** does not depend on where a SMILES writes mobile hydrogens. On by default; it can be turned off to reproduce the reference implementation.
_Avoid_: standardisation (it covers more than tautomers)

**Canonical tautomer**:
The highest-scoring tautomer of a molecule under RDKit's scoring, ties broken by canonical SMILES. Tautomers move hydrogens and bond orders only, so atom ids do not change.

**Overlap**:
Atoms shared between matches, either of the same **Substructure key** or of different keys; each kind can be allowed or blocked.
_Avoid_: collision

**Fingerprint**:
The count of accepted matches per **Substructure key**, in **Detection order**.
_Avoid_: vector, biosynfoni (for the counts alone)

**Coverage**:
The fraction of a molecule's atoms that lie in at least one accepted match.

**Pathway**:
The biosynthetic origin of a **Catalogue** key (shikimate, acetate, mevalonate, MEP, sugar, amino acid); it determines the key's highlight colour.
