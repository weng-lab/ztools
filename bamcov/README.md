# bamcov

A one-pass replacement for the `get_coverage` rule of the WGBS Snakemake pipeline
(`/data/zusers/phanh/mohd/pipelines/wgbs-smk/workflow/rules/mapping.smk`):

| Before | After |
|---|---|
| `bedtools genomecov -ibam BAM -bg -strand -` and `… -strand +` (two full reads of the BAM), then `bedGraphToBigWig` twice | `bamcov get-coverage` (one read of the BAM, both strands, bigWigs written as it goes) |

Same outputs: the bedGraphs are **byte-identical** to the ones bedtools writes, and the bigWigs
hold **the same values** as the ones `bedGraphToBigWig` writes (checked on a full sample, below).
So the rule changes only its command, and the files of the 592 samples already done stay valid.

| EB100997 (61 GB BAM, 1.05 billion records) | before | after: drop-in (steps below) | after: [later improvements](#later-improvements) |
|---|---|---|---|
| Rule changes | | the command only | + smaller profile, `--no-bedgraphs` |
| Wall time | ≤ 76 min (2026-12-02, from file times); over 5 h on 2026-12-26 with the cluster busy | **13 min 7 s** | **7 min 23 s** |
| Requested | 13 CPUs, 125 GB, cascadelake only | unchanged | 8 CPUs, 8 GB, any blade |
| Peak memory | ~4 GB | 286 MB | 262 MB |
| Read from / written to CephFS | 164 GB / 50 GB | 61 GB / 48 GB | 61 GB / 6 GB |
| Outputs vs. the 12-02 files | | bedGraphs byte-identical, bigWigs 0 records differ | bigWigs 0 records differ |

The drop-in column was measured 2026-12-29 as the pipeline would run it: the old profile's
resources (13 CPUs, 125 GB, no `--tmp`), inside the rule's Apptainer image with `-B /data`, on
z1055 (job 4221827). The bigWig files differ byte-wise from `bedGraphToBigWig`'s (block layout;
3.1 GB instead of 4.0 GB), not in any value.

Why it's faster, with the data flow before and after: [../docs/bamcov.md](../docs/bamcov.md).

## The old rule

```python
rule get_coverage:
    ...
    shell:
        """
        exec >> {log} 2>&1
        echo "$(date --iso=seconds): Running bedtools genomecov"
        parallel -j 2 bedtools genomecov -ibam {input.bam} -bg -strand {{1}} '>' {{2}} ::: - + :::+ {output.coverage_bedgraphs}
        echo "$(date --iso=seconds): Running bedGraphToBigWig"
        parallel -j 2 bedGraphToBigWig {{1}} {input.chromsizes} {{2}} ::: {output.coverage_bedgraphs} :::+ {output.coverage_bigwigs}
        touch {output.signal}
        """
```

```yaml
# profile/slurm/config.yaml (before)
  get_coverage:
    runtime: 720
    threads: 13
    cpus_per_task: 13
    slurm_partition: 12hours,5days,long
    constraint: cascadelake
    slurm_extra: "--exclude=z[1079] --cpu-freq=High-High:Performance"
    mem_mb: 125000
```

`bedtools genomecov` is single-threaded and keeps one counter per base of the chromosome. Two
of them run side by side, each reading the whole 61 GB BAM from CephFS, and each writing a
21 GB bedGraph back to CephFS. `bedGraphToBigWig` then reads those 42 GB again. The 13 CPUs and
125 GB are never used: the job spends its time waiting on CephFS.

## How to convert the pipeline

Do these steps once, as yourself, on a login node (z010–z014) or any blade.

### 1. Get the code and build it

You need Rust once per account (no root):

```bash
curl --proto '=https' --tlsv1.2 -sSf https://sh.rustup.rs | sh -s -- -y
source ~/.cargo/env
```

Then clone (or update) and build. `ztools` is a private repo in the weng-lab org:

```bash
cd ~
gh repo clone weng-lab/ztools          # first time; later: cd ~/ztools && git pull
cd ztools
./build.sh                             # runs the tests, then builds static binaries into dist/
ls -l dist/                            # bamcov, bedmethyl, bwcmp, SHA256SUMS
```

### 2. Put the binary where the jobs can see it

The binary is statically linked, so it runs on every blade (Ubuntu 24.04 or 26.04) and inside
the rule's Apptainer container. `/data` is visible inside the container:

```bash
mkdir -p /data/zusers/$USER/bin
install -m 755 dist/bamcov dist/bwcmp /data/zusers/$USER/bin/
/data/zusers/$USER/bin/bamcov --version
```

### 3. Point the pipeline at it

In `config/config.yml`, next to the `bedmethyl` line if you have one:

```yaml
bamcov: "/data/zusers/phanh/bin/bamcov"
```

### 4. Change the rule (command only)

`workflow/rules/mapping.smk`, rule `get_coverage`: inputs and outputs stay as they are.

```diff
     container: "docker://clarity001/wgbs-smk:latest"
     log: "results/logfiles/get_coverage/{barcode}.log"
+    params:
+        bamcov=config["bamcov"],
     shell:
         """
         exec >> {log} 2>&1
 
-        echo "$(date --iso=seconds): Running bedtools genomecov"
-        parallel -j 2 bedtools genomecov -ibam {input.bam} -bg -strand {{1}} '>' {{2}} ::: - + :::+ {output.coverage_bedgraphs}
-
-        echo "$(date --iso=seconds): Running bedGraphToBigWig"
-        parallel -j 2 bedGraphToBigWig {{1}} {input.chromsizes} {{2}} ::: {output.coverage_bedgraphs} :::+ {output.coverage_bigwigs}
+        {params.bamcov} get-coverage --bam {input.bam} --chromsizes {input.chromsizes} \
+            --bedgraphs {output.coverage_bedgraphs} --bigwigs {output.coverage_bigwigs} \
+            --threads {threads}
 
         touch {output.signal}
         """
```

`{output.coverage_bedgraphs}` and `{output.coverage_bigwigs}` expand to the two files each, minus
strand first, which is the order bamcov expects (`--bigwigs NEG POS`).

### 5. Leave the Slurm profile as it is

Nothing else in the pipeline changes: the inputs, the outputs (bedGraphs included), the
container, the log and the `get_coverage` entry in `profile/slurm/config.yaml` all stay. bamcov
takes `--threads {threads}` (13) and uses a fraction of the 125 GB. It builds the outputs in the
job's private `/tmp`, which Slurm puts on the blade's local `/tmpslurm` (3.4–5.8 TB on the
cascadelake blades); about 50 GB per sample, freed when the job ends.

The profile can be made much smaller later: see "Later improvements" below.

### 6. Don't rerun finished samples

Snakemake reruns a job when its shell command changes, so after step 4 it would redo all 592
samples that are already done. Check before starting:

```bash
snakemake --profile profile/slurm -n | grep -c 'rule get_coverage:'
```

If that counts more than the samples still to do, run with `--rerun-triggers mtime` (only
newer inputs trigger a rerun):

```bash
snakemake --profile profile/slurm --rerun-triggers mtime
```

This matters more because **632 of the bigWigs under `results/get_coverage/` are symlinks** (made
by root on 2026-08-18) to the published files in
`/data/projects/mohd/data/Molecular/1_WGBS/MOHD_<sample>/…_GRCh38_v0.bigWig`. A rerun would
replace each link with a new file: the published copy stays as it is, but the pipeline's output
would stop pointing at it.

### 7. Test one sample against an old output

Run one finished sample into a scratch directory and compare. Use shared storage for the test
output, not `/tmp`: each Slurm job's `/tmp` is private and gone when the job ends.

```bash
cd /data/zusers/phanh/mohd/pipelines/wgbs-smk
S=EB100997
T=/zata/scratch/$USER/bamcov-test
mkdir -p $T
srun -p 4hours -c 8 --mem 8G --tmp 60G -t 1:00:00 \
  /data/zusers/$USER/bin/bamcov get-coverage --bam results/mapping/$S/$S.bam \
    --chromsizes results/indexes/chromsizes.tsv \
    --bedgraphs $T/${S}_coverage_neg.bg $T/${S}_coverage_pos.bg \
    --bigwigs $T/${S}_coverage_neg.bw $T/${S}_coverage_pos.bw --threads 8

for s in neg pos; do
  cmp $T/${S}_coverage_$s.bg results/get_coverage/$S/${S}_coverage_$s.bg && echo "$s.bg identical"
  /data/zusers/$USER/bin/bwcmp $T/${S}_coverage_$s.bw results/get_coverage/$S/${S}_coverage_$s.bw | tail -1
done
#   neg.bg identical
#   785433041 records compared, 0 differ
#   pos.bg identical
#   784591186 records compared, 0 differ
rm -r $T
```

The bigWig files differ byte-wise (bigtools lays out blocks and zoom levels differently from
`bedGraphToBigWig`, and compresses better: 3.1 GB instead of 4.0 GB); the values in them are
the same.

### 8. Run the pipeline as usual

```bash
snakemake --profile profile/slurm --rerun-triggers mtime
```

To roll back, revert steps 3 and 4. Nothing else changed.

## Later improvements

Not needed for the switch; each can be done on its own once bamcov is in use.

### Right-size the Slurm profile

```yaml
# profile/slurm/config.yaml (after)
  get_coverage:
    runtime: 60
    threads: 8
    cpus_per_task: 8
    slurm_partition: 4hours,12hours,5days,long
    slurm_extra: "--exclude=z[1079] --tmp=60G"   # --tmp=10G without the bedGraphs
    mem_mb: 8000
```

- **8 CPUs:** decompressing the BAM is the work; 8 threads read a 61 GB BAM in about 11 minutes.
  More threads mostly wait on CephFS.
- **8 GB:** the process peaks under 300 MB. The rest is room for the page cache while the files
  are written.
- **`--tmp=60G`:** the outputs are built in the job's private `/tmp`, which is the blade's local
  NVMe (`/tmpslurm`), about 50 GB per sample with the bedGraphs. This asks Slurm for a blade
  with that much free local space. `/tmp` is emptied when the job ends; bamcov only moves
  finished files to `/data`.
- **No `constraint: cascadelake`:** nothing here needs the newer CPUs, and the older (broadwell)
  blades are usually idle. Without the constraint the jobs start sooner.
- **No `--cpu-freq`:** the job is not CPU-bound.
- **`runtime: 60`:** 11 minutes measured; the rest is headroom for a busy CephFS.

### Stop keeping the bedGraphs

The two bedGraphs are only an intermediate step: no other rule reads them, and the bigWigs
hold the same data. They are ordinary outputs (not `temp()`) on `/data`, which is CephFS: on
2026-12-29, 1,200 of them for 600 samples, 23.6 TB in all, about 40 GB per finished sample,
against 2.2 TB for the bigWigs. To stop writing them, take them out of the rule:

```diff
     output:
         signal="results/get_coverage/{barcode}/.continue",
-        coverage_bedgraphs=[ "results/get_coverage/{barcode}/{barcode}_coverage_neg.bg", "results/get_coverage/{barcode}/{barcode}_coverage_pos.bg", ],
         coverage_bigwigs=[
 ...
-            --bedgraphs {output.coverage_bedgraphs} --bigwigs {output.coverage_bigwigs} \
+            --no-bedgraphs --bigwigs {output.coverage_bigwigs} \
```

`--no-bedgraphs` says so explicitly: bamcov refuses to run with neither `--bedgraphs` nor
`--no-bedgraphs`, so the bedGraphs are never dropped by accident. The bigWigs come out
byte-identical either way (the bedGraph text is a side output of the same sweep; a test checks it).

Then each job writes 6 GB to `/data` instead of 48 GB, and needs about 10 GB of local `/tmp` instead of 50.
Measured 2026-12-29 on EB100997 with `--no-bedgraphs` (8 threads, z1058): **7 min 23 s**, 262 MB
peak, bigWigs 785,433,041 and 784,591,186 records compared against the 12-02 pipeline output,
**0 differ**.
Whether to delete the existing bedGraphs is your call; nothing in the pipeline reads them.

## Reference

```
bamcov get-coverage --bam BAM --chromsizes FILE --bigwigs NEG POS
                    (--bedgraphs NEG POS | --no-bedgraphs)
                    [--threads N] [--log-file FILE] [--exact]
```

| Option | |
|---|---|
| `--bam` | Coordinate-sorted BAM. An unsorted one stops with an error, before any output is written. |
| `--chromsizes` | `name<TAB>size`, as for `bedGraphToBigWig`. A chromosome with reads that is missing from it, or shorter than the BAM header says, is an error (as in `bedGraphToBigWig`). |
| `--bigwigs NEG POS` | The two bigWigs, minus strand first. |
| `--bedgraphs NEG POS` | The two bedGraphs, minus strand first. |
| `--no-bedgraphs` | Write only the bigWigs. One of `--bedgraphs` and `--no-bedgraphs` is required. |
| `--threads` | Default: `$SLURM_CPUS_PER_TASK`, else every CPU. |
| `--log-file` | Also append the log lines to this file (they always go to stdout). |
| `--exact` | Write depths of 1,000,000 and more as exact integers (see below). |

Exit status 0 when all outputs are in place, 1 on any error. Outputs only appear under their
final names once complete (copied next to the target, then renamed), so a failed or cancelled
job never leaves a half-written file that Snakemake could take for a finished one.

## What exactly it computes

The same as `bedtools genomecov -ibam BAM -bg -strand ±` as the rule runs it (checked byte for
byte on a full sample):

- Every **mapped** record counts (flag 0x4 unset), including secondary, supplementary,
  duplicate and QC-fail records: bedtools doesn't filter them either.
- Strand is the record's own (flag 0x10), with no mate flipping.
- CIGAR `M`, `=`, `X` cover the reference. `D` does not (a deletion splits the read into
  blocks). `N` does, because the rule doesn't use `-split`. `I`, `S`, `H`, `P` cover nothing.
- Depth is clipped at the chromosome end. Only positions with depth > 0 are written, and
  neighbouring positions with the same depth form one interval.
- **Large depths are printed the way bedtools prints them.** bedtools writes the depth through
  C++'s default number format, six significant digits, so from 1,000,000 on a depth such as
  15,159,509 comes out as `1.51595e+07`. `bedGraphToBigWig` reads that back as 15,159,500, so
  the old bigWigs hold the rounded value. bamcov does the same by default, so new and old
  samples agree. With `--exact` it writes 15159509 in both files. In EB100997 this concerns
  398 bases (319 intervals) of 5.8 billion covered bases.

### A note on those depths

A depth of 15 million reads at one base (EB100997, chr1:56,390,661, + strand) is many orders
of magnitude above the depth almost everywhere else. It is almost certainly a pile-up of reads that mapped to the same
spot (a repeat or an artefact of the reference), and it may be worth masking before the
bigWigs are used for anything quantitative.
