# ztools

Fast, low-memory replacements for heavy steps in Weng Lab pipelines, written in Rust and
built as static binaries that run on any blade and inside Apptainer containers.

| Tool | Replaces | Write-up |
|---|---|---|
| [`bedmethyl`](bedmethyl/) | `extract_signal.py`, `get_methylc.py` (WGBS pipeline) | [docs/bedmethyl.md](docs/bedmethyl.md) |
| [`bamcov`](bamcov/) | `bedtools genomecov -bg -strand` + `bedGraphToBigWig` (WGBS `get_coverage`) | [docs/bamcov.md](docs/bamcov.md) |
| `bwcmp` (example in `bedmethyl/`) | — | compares two bigWigs record by record |

## Build

```bash
./build.sh            # cargo test, then static musl binaries in dist/
./build.sh --no-test
```

You need Rust (rustup) and gcc. `build.sh` adds the `x86_64-unknown-linux-musl` target if
it's missing. Binaries and `SHA256SUMS` land in `dist/` (not committed).

## Layout

A Cargo workspace: one directory per tool, each with its own README. Write-ups that explain
why a tool exists go in `docs/`.

## License

MIT — see [LICENSE](LICENSE).
