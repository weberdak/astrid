# Developer Guide

How to set up your environment and check changes. Run all commands from the repository root.

## Set up Rust

Install Rust by following the [official instructions](https://www.rust-lang.org/tools/install).

Then install the development tools:

```sh
rustup component add clippy rustfmt llvm-tools-preview
cargo install taplo-cli --locked
cargo install cargo-llvm-cov --locked
```

## Set up Node.js

[Node.js](https://nodejs.org/) is needed for the Markdown and JSON tools:

```sh
npm install -g markdownlint-cli2 prettier
```

## Editor

VS Code is optional. If you use it, install the recommended extensions when
prompted to format on save.

## Rust checks

```sh
cargo fmt --check
cargo clippy --all-targets --all-features -- -D warnings
cargo llvm-cov --all-features --cobertura --output-path cov-rust.xml
```

The last command runs the tests with coverage. The Coverage Gutters extension
reads `cov-rust.xml`.

To apply formatting:

```sh
cargo fmt
```

## Markdown, JSON and TOML checks

```sh
markdownlint-cli2 "**/*.md" "#target"
prettier --check "**/*.{json,jsonc}"
taplo format --check
taplo lint
```

To apply fixes:

```sh
markdownlint-cli2 --fix "**/*.md" "#target"
prettier --write "**/*.{json,jsonc}"
taplo format
```
