#!/usr/bin/env bash
set -euo pipefail

echo "=== no-default-features ==="
cargo check --no-default-features

echo "=== swisseph-files only ==="
cargo check --no-default-features --features swisseph-files

echo "=== jpl only ==="
cargo check --no-default-features --features jpl

echo "=== serde ==="
cargo check --features serde

echo "=== all-features ==="
cargo check --all-features

echo "=== lib tests (no-default-features) ==="
cargo test --lib --no-default-features

echo "=== full test suite (default features) ==="
cargo test

echo "=== full test suite (embedded-ephe) ==="
cargo test --features embedded-ephe

echo "=== full test suite (embedded-ephe, embedded-stars) ==="
cargo test --features embedded-ephe,embedded-stars

echo "=== clippy (all-features) ==="
cargo clippy --all-features

echo "All feature combinations passed."
