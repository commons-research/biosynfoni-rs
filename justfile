# All CI gates, in CI order. Last line is `ci: ok` only when every gate passed.
ci: check semver
    @echo "ci: ok"

# fmt, clippy and tests.
check:
    cargo fmt --check
    cargo clippy --all-targets --all-features -- -D warnings
    cargo test --all-features

# Fails when the public API breaks without a matching version bump.
semver baseline="main":
    @command -v cargo-semver-checks >/dev/null || { echo "cargo-semver-checks missing: cargo binstall cargo-semver-checks" >&2; exit 1; }
    cargo semver-checks check-release --baseline-rev {{baseline}}
