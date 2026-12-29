//! One-pass stranded coverage from a coordinate-sorted BAM, for wgbs-smk's `get_coverage` rule:
//!
//!   bamcov get-coverage --bam {input.bam} --chromsizes {input.chromsizes} \
//!       --bedgraphs {output.coverage_bedgraphs} --bigwigs {output.coverage_bigwigs} \
//!       --threads {threads}
//!
//! or, without the bedGraphs, `--no-bedgraphs` in place of `--bedgraphs NEG POS`.
//!
//! gives the same depth as `bedtools genomecov -ibam BAM -bg -strand -/+` and the same bigWig
//! values as `bedGraphToBigWig` on those bedGraphs.

mod bam;
mod coverage;
#[macro_use]
mod log;
mod sweep;

use std::path::PathBuf;
use std::process::ExitCode;

use clap::{ArgGroup, Parser, Subcommand};

#[derive(Parser)]
#[command(version, about)]
struct Cli {
    #[command(subcommand)]
    cmd: Cmd,
}

#[derive(Subcommand)]
enum Cmd {
    /// BAM -> per-strand depth bigWigs (and bedGraphs): bedtools genomecov -bg -strand + bedGraphToBigWig
    #[command(group(ArgGroup::new("bedgraph_choice").required(true).args(["bedgraphs", "no_bedgraphs"])))]
    GetCoverage {
        /// Coordinate-sorted BAM
        #[arg(long)]
        bam: PathBuf,
        /// Chromosome sizes file (name<TAB>size), as for bedGraphToBigWig
        #[arg(long)]
        chromsizes: PathBuf,
        /// bigWig outputs: NEG POS (minus strand first, as the rule lists them)
        #[arg(long, num_args = 2, required = true, value_names = ["NEG", "POS"])]
        bigwigs: Vec<PathBuf>,
        /// bedGraph outputs: NEG POS. One of --bedgraphs or --no-bedgraphs is required
        #[arg(long, num_args = 2, value_names = ["NEG", "POS"])]
        bedgraphs: Vec<PathBuf>,
        /// Write only the bigWigs (no rule reads the bedGraphs; the bigWigs hold the same values)
        #[arg(long = "no-bedgraphs")]
        no_bedgraphs: bool,
        /// Threads [default: $SLURM_CPUS_PER_TASK, else all CPUs]
        #[arg(long)]
        threads: Option<usize>,
        /// Also append log lines to this file
        #[arg(long = "log-file")]
        log_file: Option<PathBuf>,
        /// Write depths of 1,000,000 and more as exact integers. Default: like bedtools, six
        /// significant digits ("1.51595e+07"), which is also what bedGraphToBigWig then stores
        #[arg(long)]
        exact: bool,
    },
}

fn default_threads() -> usize {
    std::env::var("SLURM_CPUS_PER_TASK")
        .ok()
        .and_then(|s| s.parse().ok())
        .unwrap_or_else(|| std::thread::available_parallelism().map(|n| n.get()).unwrap_or(1))
}

fn main() -> ExitCode {
    let cli = Cli::parse();
    match cli.cmd {
        Cmd::GetCoverage { bam, chromsizes, bigwigs, bedgraphs, no_bedgraphs: _, threads, log_file, exact } => {
            if let Some(p) = &log_file {
                if let Err(e) = log::to_file(p) {
                    eprintln!("cannot open log file {}: {e}", p.display());
                    return ExitCode::from(1);
                }
            }
            let [bw_neg, bw_pos]: [PathBuf; 2] = bigwigs.try_into().expect("clap enforces 2 values");
            let bedgraphs = match bedgraphs.len() {
                0 => None,
                _ => Some(<[PathBuf; 2]>::try_from(bedgraphs).expect("clap enforces 2 values")),
            };
            let args = coverage::Args {
                bam,
                chromsizes,
                bedgraphs,
                bigwigs: [bw_neg, bw_pos],
                threads: threads.unwrap_or_else(default_threads).max(1),
                exact,
            };
            match coverage::run(&args) {
                Ok(()) => ExitCode::SUCCESS,
                Err(e) => {
                    error!("{e:#}");
                    ExitCode::from(1)
                }
            }
        }
    }
}
