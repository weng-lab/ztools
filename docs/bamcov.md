# bamcov: WGBS coverage in 11 minutes instead of hours

For phanh and Jill. How to switch the pipeline over is in
[../bamcov/README.md](../bamcov/README.md). This page explains what was slow and why the
replacement isn't.

## The problem

On 2026-12-26 the pipeline's `get_coverage` jobs had been running for over five hours each.
Each job held 13 CPUs and 125 GB on one of the newer (cascadelake) blades. What was running
inside each one: two single-threaded `bedtools genomecov` processes at about 3% CPU each, both
in state `D`, which means waiting for the disk. Six of these jobs held about 84 CPUs and 750 GB
between them while using less than one CPU.

What one job does with one sample (EB100997, a typical one):

```
                    /data (CephFS, over the network)
  ┌──────────────────────────────────────────────────────────────┐
  │  EB100997.bam  61 GB                                          │
  └───────┬───────────────────────────────┬──────────────────────┘
          │ read all 61 GB                │ read all 61 GB again
          ▼                               ▼
  bedtools genomecov -strand -    bedtools genomecov -strand +      (1 CPU each,
          │                               │                          mostly waiting)
          ▼ write 21 GB                   ▼ write 21 GB
  ┌──────────────────────────────────────────────────────────────┐
  │  _neg.bg  21 GB                 _pos.bg  21 GB                │  /data
  └───────┬───────────────────────────────┬──────────────────────┘
          │ read 21 GB                    │ read 21 GB
          ▼                               ▼
     bedGraphToBigWig               bedGraphToBigWig
          │ write 4 GB                    │ write 4 GB
          ▼                               ▼
  ┌──────────────────────────────────────────────────────────────┐
  │  _neg.bw  4 GB                  _pos.bw  4 GB                 │  /data
  └──────────────────────────────────────────────────────────────┘

  network traffic per sample: 164 GB read + 50 GB written = 214 GB
```

Three things make it slow:

1. **The BAM is read twice**, once per strand, although one pass sees every read of both strands.
2. **BAM decompression is single-threaded.** A BAM is compressed in 64 KB blocks that can
   be decompressed in parallel, but bedtools does them one after another.
3. **Everything goes over the network to CephFS**, including two 21 GB intermediate files
   that are written only to be read back once and converted.

With all the blades busy, CephFS slows down for everyone, and these jobs wait longer still:
at most 76 minutes on 2026-12-02 (from the file times: BAM written 16:56, coverage done
18:12), over five hours on 2026-12-26.

## The solution

```
                    /data (CephFS)
  ┌──────────────────────────────────────────────────────────────┐
  │  EB100997.bam  61 GB                                          │
  └───────┬──────────────────────────────────────────────────────┘
          │ read once
          ▼
  ┌─────────────────────────── bamcov (one job, 8 threads) ──────┐
  │  decompress the BAM blocks on 7 threads                       │
  │        │                                                      │
  │        ▼                                                      │
  │  one sweep over the reads, both strands at once ──► depth     │
  │        │                                         (a few MB    │
  │        ▼                                          of memory)  │
  │  bigWig writers (compress in parallel) + bedGraph text        │
  └───────┬──────────────────────────────────────────────────────┘
          │ written to the job's own /tmp = the blade's local NVMe
          ▼
     /tmpslurm/…  _neg.bg _pos.bg _neg.bw _pos.bw   (built here)
          │ copied once, when complete, then renamed into place
          ▼
  ┌──────────────────────────────────────────────────────────────┐
  │  _neg.bg  _pos.bg  _neg.bw  _pos.bw                           │  /data
  └──────────────────────────────────────────────────────────────┘

  network traffic per sample: 61 GB read + 48 GB written = 109 GB
  (61 + 6 GB = 67 GB if the bedGraphs are no longer kept)
```

- **One read of the BAM.** Each read goes to the plus or minus strand as it comes past.
- **Parallel decompression.** The BAM's compressed blocks are decompressed on several threads
  at once, so reading is limited by the network, not by one CPU.
- **Almost no memory.** The BAM is sorted by position, so once a read starting at position *s*
  has been seen, no later read can change the depth before *s*. The depth up to *s* can be
  written out at once. The only thing kept is the list of reads still overlapping the current
  position (about the read depth), instead of a counter for every base of the chromosome.
- **Local disk for the work.** The files are built in the job's `/tmp`, which on the blades
  is local NVMe set aside for jobs (`/tmpslurm`), then copied to `/data` in one sequential
  write each. A job that fails or is cancelled leaves nothing half-written behind.

### Exactly the same output

The test on EB100997 compared the new outputs with the ones the pipeline made on 2026-12-02:

| File | Result |
|---|---|
| `EB100997_coverage_neg.bg` (21.1 GB) | byte-identical |
| `EB100997_coverage_pos.bg` (21.1 GB) | byte-identical |
| `EB100997_coverage_neg.bw` | 785,433,041 records compared, 0 differ |
| `EB100997_coverage_pos.bw` | 784,591,186 records compared, 0 differ |
| both bigWigs again, with `--no-bedgraphs` (2026-12-29, z1058, 7 min 23 s) | 0 differ |
| all four again, inside the rule's Apptainer image with `-B /data` (2026-12-29, z1055, job 4221827) | bedGraphs byte-identical, bigWigs 0 differ |

To get there, bamcov copies one bedtools habit: bedtools prints depths of a million and more
with six significant digits (`1.51595e+07` for 15,159,509), and `bedGraphToBigWig` then stores
that rounded number. bamcov does the same, so new samples match the 592 done the old way.
`--exact` turns it off. In EB100997 it concerns 398 bases out of 5.8 billion.

## Results (2026-12-26, EB100997, blade z1060, 8 threads)

| | bedtools + bedGraphToBigWig | bamcov |
|---|---|---|
| Wall time | ≤ 76 min (12-02), 5 h+ (12-26) | 11 min 17 s |
| CPUs requested / used | 13 / ~2 | 8 / 5.5 average |
| Memory requested / used | 125 GB / ~4 GB | 8 GB / 274 MB |
| Blades it can run on | cascadelake only | any |
| Read from / written to CephFS | 164 GB / 50 GB | 61 GB / 48 GB (6 GB without bedGraphs) |

## Using it in the pipeline

The command change (outputs unchanged), the new `get_coverage` profile entry, how to avoid rerunning the 592 finished
samples: [../bamcov/README.md](../bamcov/README.md), "How to convert the pipeline".

## Worth fixing at the same time

- **The bedGraphs.** No rule reads them, and the bigWigs hold the same data. They take
  about 40 GB per sample on CephFS, 23.6 TB in all on 2026-12-29 (the bigWigs: 2.2 TB). The README shows how to stop
  writing them (`--no-bedgraphs`).
- **The same pattern in other rules.** Most rules in the profile ask for `constraint:
  cascadelake` and 125–500 GB. The two `bedmethyl` steps showed the same thing: the real need
  was a few hundred MB. Without the constraint, jobs can also start on the older blades, which
  are usually idle.
- **A pile-up at chr1:56,390,661** (15 million reads on the + strand of EB100997): likely a
  repeat or reference artefact, worth masking before quantitative use of the bigWigs.
