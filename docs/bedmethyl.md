# bedmethyl: the WGBS signal steps without 500 GB jobs

## The problem

The WGBS Snakemake pipeline (`/data/zusers/phanh/mohd/pipelines/wgbs-smk`) runs two Python
steps per sample after gemBS has produced the per-context bedMethyl files
(`<barcode>_{cpg,chg,chh}.bed.gz`, ~1.1 billion lines per sample, ~850 million of them CHH):

- **`extract_signal.py`** converts the three files into six strand-specific bigWigs
  (CpG, CHG, CHH × +/−).
- **`get_methylc.py`** merges the three files into one sorted, bgzipped, tabix-indexed
  `<barcode>_methylc.bed.gz`.

Both read whole files into memory with Polars (`pl.read_csv`, all 14 columns, five of them
strings):

- `extract_signal.py` does it **six times**, once per output, because each strand re-reads
  its file. Then it writes a bedGraph, `sort`s it and runs `bedGraphToBigWig`.
- `get_methylc.py` loads all three files, concatenates and **sorts them in RAM**, writes a
  25 GB uncompressed bed to CephFS, then bgzips it there (reading and writing it a second
  time).

Measured on the blades (Dec 2026), the single Python process held **345 GB**
(extract_signal) and **284 GB** (get_methylc) of anonymous memory, with job cgroup peaks of
~415 GB. So the profile asks `mem_mb: 500000` for both rules, and that was the cluster-wide
problem:

- On 2026-12-23, **24 of the 26 cascadelake blades had 100% of their memory allocated
  while only 12–32 of their 104 CPUs were in use.** Two of these jobs fill a 1 TB blade.
- The rest of the blade's ~90 CPUs could take nothing that needed memory. 472 jobs were
  pending on `ReqNodeNotAvail`, while broadwell blades sat idle because every rule pins
  `constraint: cascadelake`.
- The steps were also slow: 2.5–3 h each, and a 12 h timeout for one sample of
  extract_signal.

What a cascadelake blade (1 TB, 104 CPUs) looked like, and what it looks like once these jobs
ask for 8 GB:

```mermaid
flowchart LR
    subgraph before["Before: one blade, memory-full"]
        direction TB
        b1["extract_signal<br/>6 CPUs · 488 GB"]
        b2["get_methylc<br/>6 CPUs · 488 GB"]
        bfree["92 CPUs idle<br/>0 GB free: no other job fits"]
        b1 --- b2 --- bfree
    end
    subgraph after["After: same blade, CPU-bound"]
        direction TB
        a1["17 jobs<br/>each 6 CPUs · 8 GB<br/>= 102 CPUs · 136 GB"]
        afree["2 CPUs idle<br/>~840 GB free for other work"]
        a1 --- afree
    end
    before ==>|"mem_mb 500000 → 8000"| after
    style bfree fill:#f8d7da,stroke:#c0392b
    style afree fill:#d4edda,stroke:#27ae60
```

## Why it doesn't need the memory

gemBS writes bedMethyl files that are:

1. **BGZF** (block gzip), so independent blocks can be decompressed in parallel;
2. **already sorted** by chromosome (byte order: `chr1`, `chr10`, `chr11`,
   `chr11_KI270721v1_random`, `chr12`, …) and by start within a chromosome.

So both steps are single streaming passes:

- **extract_signal:** read each file once and route each line to the + or − bigWig writer.
  A bigWig can be written from sorted input as it streams, so no sort and no bedGraph are
  needed.
- **get_methylc:** three sorted streams merged into one sorted stream (a k-way merge), then
  compressed as it's written. That's the same order a global sort would produce.

### extract_signal: before and after

```mermaid
flowchart TB
    subgraph py["extract_signal.py: 6 rounds, one per output"]
        direction LR
        pin["one of cpg / chg / chh<br/>.bed.gz"] --> pread["pl.read_csv<br/>whole file, 14 columns<br/>up to ~345 GB in RAM"]
        pread --> pfilt["filter one strand"]
        pfilt --> pbg["write bedGraph<br/>(text)"]
        pbg --> psort["sort -k1,1 -k2,2n"]
        psort --> pucsc["bedGraphToBigWig<br/>(re-parses the text)"]
        pucsc --> pout["one .bw"]
    end
    subgraph rs["bedmethyl extract-signal: each file read once, 3 files at a time"]
        direction LR
        rin["cpg / chg / chh<br/>.bed.gz (BGZF)"] --> rdec["BGZF blocks<br/>decompressed in parallel"]
        rdec --> rparse["parse lines in place<br/>6 fields, no allocation"]
        rparse -->|"strand +"| rwp["streaming bigWig writer<br/>(bigtools)"]
        rparse -->|"strand −"| rwm["streaming bigWig writer<br/>(bigtools)"]
        rwp --> rop["_pos.bw"]
        rwm --> ron["_neg.bw"]
    end
    py ~~~ rs
    style pread fill:#f8d7da,stroke:#c0392b
    style rparse fill:#d4edda,stroke:#27ae60
```

### get_methylc: before and after

```mermaid
flowchart TB
    subgraph py["get_methylc.py"]
        direction LR
        q1["chh.bed.gz"] --> qload
        q2["chg.bed.gz"] --> qload
        q3["cpg.bed.gz"] --> qload
        qload["load all three<br/>pl.concat"] --> qsort["sort 1.1e9 rows in RAM<br/>~284 GB"]
        qsort --> qcsv["write 25 GB<br/>uncompressed bed<br/>on CephFS"]
        qcsv --> qbgz["bgzip<br/>(reads it all again)"]
        qbgz --> qtbx["tabix"]
    end
    subgraph rs["bedmethyl get-methylc"]
        direction LR
        r1["chh.bed.gz"] --> t1["reader thread"]
        r2["chg.bed.gz"] --> t2["reader thread"]
        r3["cpg.bed.gz"] --> t3["reader thread"]
        t1 --> merge["3-way merge<br/>smallest (chr, start) first<br/>inputs already sorted"]
        t2 --> merge
        t3 --> merge
        merge --> wbgz["BGZF writer<br/>compresses on N threads"]
        wbgz --> out["_methylc.bed.gz"] --> rtbx["tabix"]
    end
    py ~~~ rs
    style qsort fill:#f8d7da,stroke:#c0392b
    style merge fill:#d4edda,stroke:#27ae60
```

The merge only ever holds the next record of each input, so its memory stays the same
however big the sample is.

## The solution

`bedmethyl` is one static Rust binary with two subcommands. They take **the same flags as the
Python scripts**:

```text
python workflow/rules/scripts/extract_signal.py ARGS  ->  bedmethyl extract-signal ARGS
python workflow/rules/scripts/get_methylc.py ARGS     ->  bedmethyl get-methylc ARGS
```

How it's built:

- BGZF blocks are decompressed on several threads (`noodles-bgzf` with libdeflate). Other
  inputs fall back to plain gzip or plain text.
- Lines are parsed in place from one reused buffer: no allocation per line, and only the six
  needed fields are touched. Integer percentages (every value gemBS writes) go through a
  0–100 lookup table for both the value and its printed form.
- extract-signal runs the three files concurrently, each feeding two streaming bigWig
  writers ([bigtools](https://docs.rs/bigtools)) through bounded channels. Their temp data
  goes to `$TMPDIR`, which in a job is the private `/tmp` on the blade's local NVMe
  (`/tmpslurm`).
- get-methylc runs one reader thread per input, merges in the main thread, and writes
  through a multithreaded BGZF writer straight to `<barcode>_methylc.bed.gz`, then runs
  `tabix -p bed` as before. Nothing uncompressed ever touches CephFS.
- Sortedness is checked as the data streams. Unsorted input is an error naming the line;
  it doesn't produce silently wrong output.
- Outputs are written as `*.tmp` and renamed when complete, so a killed job never leaves a
  half-written file under the final name.

### Exactly the same output

- **Values.** Polars computes `level / 100` on a Float32 column by multiplying with the
  reciprocal, so 5 % becomes `0.049999997`, not `0.05`. `bedmethyl` does the same. A unit
  test checks all 101 level strings against a released `_methylc.bed.gz`.
- **methylc text** matches Polars `write_csv` (shortest f32 form: `0.0`, `0.91999996`,
  `1.0`). On equal (chr, start) the order is CHH, CHG, CG (the concat order).
- **bigWigs** contain the same (start, end, value) records. Zoom levels and block layout
  come from bigtools rather than `bedGraphToBigWig`, so the files differ byte-wise but not
  in data. `bwcmp A.bw B.bw` checks this.
- **extract-signal failure behaviour** is unchanged: every output is attempted, `.continue`
  is touched, exit 1 if any output failed, and an empty strand gives a 0-byte file.

## Results (2026-12-23, real samples, broadwell blades)

Both runs used the same samples as recent Python runs of the pipeline and compared against
those outputs.

| | Python (pipeline run) | bedmethyl | |
|---|---|---|---|
| **extract_signal**, EB101187 | 3 h 02 min, 6 CPUs, 488 GB requested (~400 GB used) | **5 min 53 s**, 6 CPUs, **174 MB RSS** | 31× faster |
| ↳ output check | — | 6 bigWigs, **1,137,433,273 records, 0 differ** (`bwcmp`) | |
| **get_methylc**, EB101074 | 2 h 39 min, 26 CPUs, 488 GB requested (~300 GB used) | **6 min 24 s**, 8 CPUs, **124 MB RSS** | 25× faster |
| ↳ output check | — | 1,137,433,273 lines, **decompressed md5 identical** (`15fd69ca…`) | |

The job cgroups still reached their 16 GB limit: that's page cache from writing the outputs,
which the kernel reclaims (no OOM). A request of **4–6 CPUs and 8 GB** is comfortable for
either step. A 104-CPU blade then fits 17 six-CPU jobs instead of two: CPU becomes the limit,
not memory.

The `.bed.gz` from bedmethyl is 6.3 GB against 7.4 GB from `bgzip` (libdeflate compresses
better). It's still standard BGZF, readable by `zcat`, `tabix` and htslib.

## Using it in the pipeline

The full walkthrough (clone, build, install, rule diffs, profile, avoiding reruns of finished
samples, testing one sample against old outputs) is in
[bedmethyl/README.md → How to convert the pipeline](../bedmethyl/README.md#how-to-convert-the-pipeline).
In short:

1. `./build.sh` → `dist/bedmethyl`. Put it somewhere the jobs can read, on a path bound into
   the pipeline's Apptainer container (the binary is static, so it runs inside any
   container).
2. In `workflow/rules/extract.smk`, swap the two `python workflow/rules/scripts/…py`
   commands for `bedmethyl extract-signal` / `bedmethyl get-methylc`. The arguments stay as
   they are. `--threads` defaults to `$SLURM_CPUS_PER_TASK`.
3. In `profile/slurm/config.yaml`, for `extract_signal` and `get_methylc`: `mem_mb: 8000`,
   `threads`/`cpus_per_task: 6`, `runtime: 60`, and drop `constraint: cascadelake`.

get-methylc still calls `tabix` (as the Python script did), so it needs htslib in the
container, as today. It passes `-f`, so a rerun over an old `.tbi` works.

## Not covered here, but worth fixing in the same profile

From the same review: most other rules also ask for 244 GB and use a few GB (`calling`:
1.2 GB peak, 4,750 jobs a week). `calling` also copies the whole BAM and FASTA to `/tmp`
for **every contig job**, ~24 full copies per sample over CephFS, so it spends its time
copying (~2% CPU).
