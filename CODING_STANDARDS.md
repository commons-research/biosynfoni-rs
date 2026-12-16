# Coding Standards

Judgement calls for review. Formatting, lints and semver breaks are enforced by `just ci` (run by `.github/workflows/ci.yml`).

## Interface

- **Owned public types.** Public signatures return types this crate defines. A std concrete type (`ChunksExact`, `slice::Iter`) or a smiles-rs/smarts-rs type in a public signature ties storage or dependencies to semver; wrap it in a crate newtype.
- **Unreachable states.** A state the public interface cannot produce is handled at one seam with a unit test, or asserted with `debug_assert!`. Guards repeated across call sites are flagged.

## Tests

- **Fixed expectations.** Assert against concrete values: ids, atom indices, match sets, `Pathway::X.colour()`. An expectation computed through the code under test (calling the same accessor the implementation calls, or reading the output being checked) proves nothing; flag it.

## Versioning

- **Version per spec.** Each spec PR bumps `Cargo.toml` once: breaking → minor (0.x → 0.(x+1)), additive → patch. `just semver` only guards the breaking case.

## Naming

- **Glossary terms.** Names, doc comments and test names use `GLOSSARY.md`'s terms for domain concepts and none of its avoided synonyms.
