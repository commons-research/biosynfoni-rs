# Coding Standards

Judgement calls for review. Formatting, lints and semver breaks are enforced by CI (`.github/workflows/ci.yml`).

## Tests

- **Fixed expectations.** Assert against concrete values: ids, atom indices, match sets, `Pathway::X.colour()`. An expectation computed through the code under test (calling the same accessor the implementation calls, or reading the output being checked) proves nothing; flag it.

## Naming

- **Glossary terms.** Names, doc comments and test names use `GLOSSARY.md`'s terms for domain concepts and none of its avoided synonyms.
