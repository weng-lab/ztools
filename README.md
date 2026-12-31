# ztools

Fast, low-memory replacements for heavy steps in Weng Lab pipelines, written in Rust and
built as static binaries that run on any blade and inside Apptainer containers.

| Tool | Replaces | Write-up |
|---|---|---|
| [`bedmethyl`](bedmethyl/) | `extract_signal.py`, `get_methylc.py` (WGBS pipeline) | [docs/bedmethyl.md](docs/bedmethyl.md) |
| [`bamcov`](bamcov/) | `bedtools genomecov -bg -strand` + `bedGraphToBigWig` (WGBS `get_coverage`) | [docs/bamcov.md](docs/bamcov.md) |
| `bwcmp` (example in `bedmethyl/`) | — | compares two bigWigs record by record |

## At a glance

| | `bedmethyl` (`extract_signal`, `get_methylc`) | `bamcov` (`get_coverage`) |
|---|---|---|
| **Problem** | Two Python steps load whole bedMethyl files (~1.1 billion lines) into RAM, so each job asks for 500 GB and holds half a blade for ~3 h. | bedtools reads the 61 GB BAM twice, on one thread, over CephFS, so each job sits for 1–5+ h waiting on the disk while holding 13 CPUs and 125 GB. |
| **Rust solution** | The inputs are already sorted BGZF, so each file is read once with parallel decompression and streamed: into streaming bigWig writers (extract-signal) or through a 3-way merge into a BGZF writer (get-methylc). Memory stays constant. | Read the BAM once with parallel decompression and sweep both strands in one pass, keeping only the reads that overlap the current position. Outputs are built on the blade's local disk, then copied to `/data`. |
| **Drop-in command** | `python …/extract_signal.py ARGS` → `bedmethyl extract-signal ARGS`<br>`python …/get_methylc.py ARGS` → `bedmethyl get-methylc ARGS` | 2× `bedtools genomecov` + 2× `bedGraphToBigWig` → `bamcov get-coverage --bam BAM --chromsizes SIZES --bedgraphs NEG POS --bigwigs NEG POS --threads N` (same outputs) |
| **Output check** | extract-signal: 6 bigWigs, 1,137,433,273 records, 0 differ (`bwcmp`; the files differ byte-wise only in zoom/block layout)<br>get-methylc: 1,137,433,273 lines, decompressed md5 identical | bedGraphs: byte-identical (2 × 21.1 GB)<br>bigWigs: 785,433,041 + 784,591,186 records, 0 differ (`bwcmp`) |
| **Time and compute** (one sample) | Before (Python):<pre>                wall time   CPUs  memory used<br>extract_signal  3 h 02 min     6  ~400 GB<br>get_methylc     2 h 39 min    26  ~300 GB</pre>After (bedmethyl, 31× and 25× faster):<pre>                wall time   CPUs  memory used<br>extract-signal  5 min 53 s     6  174 MB<br>get-methylc     6 min 24 s     8  124 MB</pre> | Before (bedtools + bedGraphToBigWig):<pre>wall time       ≤ 76 min (5 h+ on a busy CephFS)<br>CPUs used       ~2 of 13<br>memory used     ~4 GB of 125 GB<br>CephFS traffic  164 GB read, 50 GB written</pre>After (bamcov):<pre>wall time       11 min 17 s<br>CPUs used       5.5 of 8<br>memory used     274 MB of 8 GB<br>CephFS traffic  61 GB read, 48 GB written</pre> |
| **Slurm request** (sbatch) | Before (`--cpus-per-task=26` for get_methylc):<pre>#SBATCH --partition=12hours,5days,long<br>#SBATCH --cpus-per-task=6<br>#SBATCH --mem=500000M<br>#SBATCH --time=12:00:00<br>#SBATCH --constraint=cascadelake<br>#SBATCH --cpu-freq=High-High:Performance</pre>After (both rules):<pre>#SBATCH --partition=4hours,12hours,5days,long<br>#SBATCH --cpus-per-task=6<br>#SBATCH --mem=8000M<br>#SBATCH --time=1:00:00</pre> | Before:<pre>#SBATCH --partition=12hours,5days,long<br>#SBATCH --cpus-per-task=13<br>#SBATCH --mem=125000M<br>#SBATCH --time=12:00:00<br>#SBATCH --constraint=cascadelake<br>#SBATCH --cpu-freq=High-High:Performance</pre>After:<pre>#SBATCH --partition=4hours,12hours,5days,long<br>#SBATCH --cpus-per-task=8<br>#SBATCH --mem=8000M<br>#SBATCH --time=1:00:00<br>#SBATCH --tmp=60G</pre> |

Measured 2026-12-23 (bedmethyl) and 2026-12-26 (bamcov) on real samples, against the
pipeline's own earlier outputs. Details are in each tool's write-up.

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
