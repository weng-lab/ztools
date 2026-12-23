//! Streaming replacements for two wgbs-smk pipeline scripts. Same flags as the Python
//! versions, so a Snakemake rule only changes its command:
//!
//!   python workflow/rules/scripts/extract_signal.py ARGS  ->  bedmethyl extract-signal ARGS
//!   python workflow/rules/scripts/get_methylc.py ARGS     ->  bedmethyl get-methylc ARGS

mod bedmethyl;
mod extract_signal;
mod get_methylc;
#[macro_use]
mod log;

use std::path::PathBuf;
use std::process::ExitCode;

use clap::{Parser, Subcommand};

#[derive(Parser)]
#[command(version, about)]
struct Cli {
    #[command(subcommand)]
    cmd: Cmd,
}

#[derive(Subcommand)]
enum Cmd {
    /// bedMethyl CHG/CHH/CpG -> six strand-specific bigWigs (extract_signal.py)
    ExtractSignal {
        /// Input BED.gz files in order: CHG, CHH, CpG
        #[arg(long = "bed-gz", num_args = 3, required = true)]
        bed_gz: Vec<PathBuf>,
        /// Chromosome sizes file
        #[arg(long)]
        chromsizes: PathBuf,
        /// Output directory for BigWig files
        #[arg(long = "output-dir")]
        output_dir: PathBuf,
        /// Sample barcode for naming output files
        #[arg(long)]
        barcode: String,
        /// Log file path (appended to)
        #[arg(long = "log-file")]
        log_file: PathBuf,
        /// Threads [default: $SLURM_CPUS_PER_TASK, else all CPUs]
        #[arg(long)]
        threads: Option<usize>,
    },
    /// Merge CHH/CHG/CpG bedMethyl into a sorted, bgzipped, indexed methylc bed (get_methylc.py)
    GetMethylc {
        #[arg(long)]
        barcode: String,
        #[arg(long)]
        chh: PathBuf,
        #[arg(long)]
        chg: PathBuf,
        #[arg(long)]
        cpg: PathBuf,
        /// Accepted for compatibility; not used (nor was it in the Python script)
        #[arg(long)]
        chromsizes: Option<PathBuf>,
        #[arg(long, default_value_t = 1)]
        threads: usize,
        #[arg(long)]
        outdir: PathBuf,
        /// Don't run tabix on the result
        #[arg(long = "no-tabix")]
        no_tabix: bool,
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
        Cmd::ExtractSignal { bed_gz, chromsizes, output_dir, barcode, log_file, threads } => {
            if let Err(e) = log::to_file(&log_file) {
                eprintln!("cannot open log file {}: {e}", log_file.display());
                return ExitCode::from(1);
            }
            let [chg, chh, cpg]: [PathBuf; 3] = bed_gz.try_into().expect("clap enforces 3 values");
            let args = extract_signal::Args {
                bed_gz: [chg, chh, cpg],
                chromsizes,
                output_dir,
                barcode,
                threads: threads.unwrap_or_else(default_threads).max(1),
            };
            match extract_signal::run(&args) {
                Ok(code) => ExitCode::from(code as u8),
                Err(e) => {
                    error!("{e:#}");
                    ExitCode::from(1)
                }
            }
        }
        Cmd::GetMethylc { barcode, chh, chg, cpg, chromsizes: _, threads, outdir, no_tabix } => {
            let args = get_methylc::Args { barcode, chh, chg, cpg, threads, outdir, tabix: !no_tabix };
            match get_methylc::run(&args) {
                Ok(()) => ExitCode::SUCCESS,
                Err(e) => {
                    error!("{e:#}");
                    ExitCode::from(1)
                }
            }
        }
    }
}
