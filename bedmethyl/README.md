# bedmethyl

Streaming Rust replacements for two scripts of phanh's WGBS Snakemake pipeline
(`/data/zusers/phanh/mohd/pipelines/wgbs-smk/workflow/rules/scripts/`):

| Python script | Rust | What it does |
|---|---|---|
| `extract_signal.py` | `bedmethyl extract-signal` | CHG/CHH/CpG bedMethyl → six strand-specific bigWigs |
| `get_methylc.py` | `bedmethyl get-methylc` | CHH+CHG+CpG bedMethyl → one sorted, bgzipped, tabix-indexed `<barcode>_methylc.bed.gz` |

Same flags as the Python scripts, so a rule changes only its command.

## Why

Both scripts read whole genome-wide bedMethyl files (CHH alone is ~1e9 rows) into Polars with
all 14 columns. `extract_signal.py` did this six times (each file once per strand) and peaked
at ~400 GB; `get_methylc.py` concatenated and sorted all three files in RAM (~300 GB), then
wrote a 25 GB uncompressed bed to CephFS and bgzipped it there. The rules ask for
`mem_mb: 500000`, so each job blocked half a 1 TB cascadelake blade while using 6–26 CPUs
(Dec 2026: 24 of 26 cascadelake blades memory-full at 12–32/104 CPUs busy).

The inputs are BGZF and already sorted by chromosome (byte order) and start, as gemBS writes
them. So:

- **extract-signal** reads each file once, decompresses BGZF blocks on several threads,
  parses lines in place (no per-line allocation) and sends `+` and `-` rows straight to two
  streaming bigWig writers ([bigtools](https://github.com/jackh726/bigtools)). There's no
  bedGraph, no `sort` and no `bedGraphToBigWig`. The three files run concurrently. The
  writers' temp data goes to `$TMPDIR` (the job's local NVMe on the blades).
- **get-methylc** is a streaming 3-way merge of the sorted inputs, compressed to BGZF on
  several threads as it is written, then `tabix -p bed` (as before).

Sortedness is checked as the data streams. An unsorted input is an error with the
offending line; it doesn't produce wrong output.

## Output compatibility

- **Values:** `level / 100` exactly as Polars computes it: f32 multiply by the reciprocal,
  so 5 % gives `0.049999997`. Unit-tested against all 101 level strings in a released
  `_methylc.bed.gz`.
- **methylc text:** byte-identical to `write_csv` (`chr start end TYPE level strand coverage`,
  shortest f32 representation such as `0.0` and `1.0`). On equal (chr, start) the order is
  CHH, CHG, CG; Polars' sort didn't guarantee an order there.
- **bigWigs:** the same (start, end, value) records. Zoom levels and block layout come from
  bigtools rather than bedGraphToBigWig, so the files are not byte-identical. Compare them
  with `cargo run --release --example bwcmp A.bw B.bw`.
- **Failure behaviour (extract-signal):** every output is attempted, `.continue` is touched,
  and the exit status is 1 if any failed. An empty strand gives a 0-byte file. Outputs
  appear only when complete (written as `*.tmp`, then renamed).
- `get-methylc` runs `tabix -f`, so a rerun over an existing `.tbi` works.
  `--no-tabix` skips it.

## Build

Static, so it runs on any blade and inside the pipeline's Apptainer container:

```bash
../build.sh    # tests, then static binaries in ../dist/
```

`--threads` defaults to `$SLURM_CPUS_PER_TASK`.

## Validation on real samples

Byte-identical methylc and record-identical bigWigs on two full samples, 25–31× faster in
~150 MB instead of ~400 GB: see [../docs/bedmethyl.md](../docs/bedmethyl.md).
