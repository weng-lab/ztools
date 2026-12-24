# bedmethyl

Streaming Rust replacements for two scripts of the WGBS Snakemake pipeline
(`/data/zusers/phanh/mohd/pipelines/wgbs-smk/workflow/rules/scripts/`):

| Python script | Rust | What it does |
|---|---|---|
| `extract_signal.py` | `bedmethyl extract-signal` | CHG/CHH/CpG bedMethyl → six strand-specific bigWigs |
| `get_methylc.py` | `bedmethyl get-methylc` | CHH+CHG+CpG bedMethyl → one sorted, bgzipped, tabix-indexed `<barcode>_methylc.bed.gz` |

Same flags as the Python scripts, so a rule changes only its command. On two full samples the
output was identical, it ran 25–31× faster, and it used ~150 MB instead of ~400 GB. The
write-up, with diagrams of the old and new data flow and of how the jobs pack onto a blade,
is in [../docs/bedmethyl.md](../docs/bedmethyl.md).

| | before (Python) | after (bedmethyl) |
|---|---|---|
| extract_signal (EB101187) | 3 h 02 min, 488 GB requested | 5 min 53 s, 174 MB RSS |
| get_methylc (EB101074) | 2 h 39 min, 488 GB requested | 6 min 24 s, 124 MB RSS |

## Before and after

### The old code, and why it needed 500 GB

`extract_signal.py` loads each whole file eagerly (all 14 columns, ~1e9 rows for CHH), and it
does this once **per strand**, so six full loads per sample. Then it writes a bedGraph, sorts
it and runs `bedGraphToBigWig`:

```python
# extract_signal.py: called 6 times per sample (cpg/chg/chh × +/-)
df = pl.read_csv(bed_gz_path, separator='\t', has_header=False, skip_rows=1,
                 schema=bed_schema                      # all 14 columns, 5 of them strings
     ).with_columns(pl.col("methylation_level") / 100)

filtered_df = df.filter(pl.col("strand") == strand).select("chr", "start", "end", "methylation_level")
filtered_df.write_csv(unsorted_bedgraph.name, include_header=False, separator='\t')
subprocess.run(f"sort -k1,1 -k2,2n {unsorted} > {sorted} && "
               f"bedGraphToBigWig {sorted} {chromsizes_path} {output_bw_path}", shell=True, check=True)
```

`get_methylc.py` loads all three files, concatenates them, **sorts ~1.1e9 rows in RAM**, writes
an uncompressed 25 GB bed to CephFS and bgzips it there:

```python
# get_methylc.py
dfs = [read_bedmethyl(f).with_columns(pl.lit(t).alias("type"))
           .select("chr", "start", "end", "type", "methylation_level", "strand", "coverage")
       for t, f in [("CHH", args.chh), ("CHG", args.chg), ("CG", args.cpg)]]
methylc_df = pl.concat(dfs).sort(["chr", "start"])
methylc_df.write_csv(methylc_file, separator="\t", include_header=False)   # 25 GB, uncompressed
subprocess.check_call(f"bgzip -f -@ {args.threads} {methylc_file}", shell=True)
subprocess.check_call(f"tabix -@ {args.threads} -p bed {methylc_file}.gz", shell=True)
```

Measured: 345 GB and 284 GB resident in a single process, so both rules ask for half a 1 TB
blade:

```yaml
# profile/slurm/config.yaml (before)
  extract_signal:
    runtime: 720
    threads: 6
    cpus_per_task: 6
    slurm_partition: 12hours,5days,long
    constraint: cascadelake
    slurm_extra: "--exclude=z[1079] --cpu-freq=High-High:Performance"
    mem_mb: 500000
  get_methylc:
    runtime: 720
    threads: 26
    cpus_per_task: 26
    slurm_partition: 12hours,5days,long
    constraint: cascadelake
    slurm_extra: "--exclude=z[1079] --cpu-freq=High-High:Performance"
    mem_mb: 500000
```

### The new commands

Same arguments as the scripts:

```bash
bedmethyl extract-signal \
    --bed-gz results/extract/EB101187/EB101187_chg.bed.gz \
             results/extract/EB101187/EB101187_chh.bed.gz \
             results/extract/EB101187/EB101187_cpg.bed.gz \
    --chromsizes results/indexes/chromsizes.tsv \
    --output-dir results/extract_signal/EB101187 \
    --barcode EB101187 \
    --log-file results/logfiles/extract_signal/EB101187.log
#   -> results/extract_signal/EB101187/EB101187_{cpg,chg,chh}_{pos,neg}.bw  + .continue

bedmethyl get-methylc \
    --barcode EB101074 \
    --chh results/extract/EB101074/EB101074_chh.bed.gz \
    --chg results/extract/EB101074/EB101074_chg.bed.gz \
    --cpg results/extract/EB101074/EB101074_cpg.bed.gz \
    --chromsizes results/indexes/chromsizes.tsv \
    --threads 6 \
    --outdir results/get_methylc/EB101074
#   -> results/get_methylc/EB101074/EB101074_methylc.bed.gz (+ .tbi)
```

Differences from the scripts:

- `--threads` is optional for `extract-signal` and defaults to `$SLURM_CPUS_PER_TASK`.
- `get-methylc --chromsizes` is accepted and ignored (the script ignored it too).
- `get-methylc --no-tabix` skips indexing. Otherwise it runs `tabix -f -p bed`, so `tabix`
  must be on `PATH`, as it was for the script (it is in the pipeline's container).

## How to convert the pipeline

Every step below is done once, by the pipeline's owner, as themselves, on a login/submit
node (z010–z014 or any blade).

### 1. Get the code and build it

You need Rust once per account (no root):

```bash
curl --proto '=https' --tlsv1.2 -sSf https://sh.rustup.rs | sh -s -- -y
source ~/.cargo/env
```

Then clone and build. `ztools` is a private repo in the weng-lab org, so use `gh` or a
GitHub account with access:

```bash
cd ~
gh repo clone weng-lab/ztools          # or: git clone https://github.com/weng-lab/ztools.git
cd ztools
./build.sh                             # runs the tests, then builds static binaries into dist/
ls -l dist/                            # bedmethyl, bwcmp, SHA256SUMS
```

### 2. Put the binary where the jobs can see it

The binary is statically linked, so it runs on any blade and inside the rules' Apptainer
container. Pick a path the container can see: `/data` is visible inside it, since the
pipeline itself runs from `/data/zusers/...`:

```bash
mkdir -p /data/zusers/$USER/bin
install -m 755 dist/bedmethyl dist/bwcmp /data/zusers/$USER/bin/
/data/zusers/$USER/bin/bedmethyl --version
```

### 3. Point the pipeline at it

In `config/config.yml`:

```yaml
bedmethyl: "/data/zusers/phanh/bin/bedmethyl"
```

### 4. Change the two rules (command only)

`workflow/rules/extract.smk`, rule `extract_signal`:

```diff
     shell:
         """
-        python workflow/rules/scripts/extract_signal.py \
+        {config[bedmethyl]} extract-signal \
             --bed-gz {input.bed_gz[0]} \
                      {input.bed_gz[1]} \
                      {input.bed_gz[2]} \
             --chromsizes {input.chromsizes} \
             --output-dir results/extract_signal/{wildcards.barcode} \
             --barcode {wildcards.barcode} \
             --log-file {log}
         """
```

rule `get_methylc`:

```diff
     shell:
         """
         exec >> {log} 2>&1

-        python workflow/rules/scripts/get_methylc.py \
+        {config[bedmethyl]} get-methylc \
             --barcode {wildcards.barcode} \
             --chh {input.chh_bed_gz} \
             --chg {input.chg_bed_gz} \
             --cpg {input.cpg_bed_gz} \
             --chromsizes {input.chromsizes} \
             --threads {resources.threads} \
             --outdir results/get_methylc/{wildcards.barcode}

         touch {output.signal}
         """
```

### 5. Right-size the two rules in the Slurm profile

```yaml
# profile/slurm/config.yaml (after)
  extract_signal:
    runtime: 60
    threads: 6
    cpus_per_task: 6
    slurm_partition: 4hours,12hours,5days,long
    slurm_extra: "--exclude=z[1079]"
    mem_mb: 8000
  get_methylc:
    runtime: 60
    threads: 6
    cpus_per_task: 6
    slurm_partition: 4hours,12hours,5days,long
    slurm_extra: "--exclude=z[1079]"
    mem_mb: 8000
```

The process itself stays under 200 MB. The 8 GB leaves room for page cache while the outputs
are written. With no `cascadelake` constraint, the jobs can also run on the broadwell blades.

### 6. Don't rerun finished samples

Snakemake reruns a job when its shell command changes (rerun trigger `code`), so after step 4
it would redo every sample that already has outputs. Check before starting:

```bash
snakemake --profile profile/slurm -n | grep -cE 'rule (extract_signal|get_methylc):'
```

If that counts finished samples, run with `--rerun-triggers mtime` (only outdated inputs
trigger a rerun) until the backlog is through.

### 7. Test one sample against an old output

Run one sample that already has Python outputs into a scratch directory, then compare. Use
shared storage, not `/tmp`: each Slurm job has its own private `/tmp`, which is gone when the
job ends.

```bash
S=EB101187
T=/zata/scratch/$USER/bm-test
mkdir -p $T
srun -p 4hours -c 6 --mem 8G -t 1:00:00 \
  /data/zusers/$USER/bin/bedmethyl extract-signal \
    --bed-gz results/extract/$S/${S}_chg.bed.gz results/extract/$S/${S}_chh.bed.gz results/extract/$S/${S}_cpg.bed.gz \
    --chromsizes results/indexes/chromsizes.tsv --output-dir $T --barcode $S --log-file $T/log

for f in $T/*.bw; do /data/zusers/$USER/bin/bwcmp $f results/extract_signal/$S/$(basename $f); done
#   ... records compared, 0 differ   (for each of the six)
```

For `get-methylc`, pick a sample that already has a `results/get_methylc/` output, run it into
the scratch directory and compare the decompressed text:

```bash
S=EB101074
srun -p 4hours -c 6 --mem 8G -t 1:00:00 \
  /data/zusers/$USER/bin/bedmethyl get-methylc --barcode $S \
    --chh results/extract/$S/${S}_chh.bed.gz --chg results/extract/$S/${S}_chg.bed.gz \
    --cpg results/extract/$S/${S}_cpg.bed.gz --threads 6 --outdir $T --no-tabix

cmp <(zcat $T/${S}_methylc.bed.gz) <(zcat results/get_methylc/$S/${S}_methylc.bed.gz) && echo identical
```

The bigWig files differ byte-wise (zoom levels and layout come from bigtools rather than
`bedGraphToBigWig`); the records in them are the same.

### 8. Run the pipeline as usual

```bash
snakemake --profile profile/slurm
```

Rolling back means reverting steps 3–5. The Python scripts are untouched.

### Updating later

```bash
cd ~/ztools && git pull && ./build.sh && install -m 755 dist/bedmethyl /data/zusers/$USER/bin/
```

## How it works

Both scripts read whole genome-wide bedMethyl files into Polars. The inputs are BGZF and
already sorted by chromosome (byte order) and start, as gemBS writes them. So:

- **extract-signal** reads each file once, decompresses BGZF blocks on several threads,
  parses lines in place (no per-line allocation) and sends `+` and `-` rows straight to two
  streaming bigWig writers ([bigtools](https://docs.rs/bigtools)). There's no bedGraph, no
  `sort` and no `bedGraphToBigWig`. The three files run concurrently. The writers' temp data
  goes to `$TMPDIR` (the job's local NVMe on the blades).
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
- **bigWigs:** the same (start, end, value) records, but not byte-identical files.
- **Failure behaviour (extract-signal):** every output is attempted, `.continue` is touched,
  and the exit status is 1 if any failed. An empty strand gives a 0-byte file. Outputs
  appear only when complete (written as `*.tmp`, then renamed).
