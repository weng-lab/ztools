//! Log lines in the format of the Python scripts' `logging` setup
//! (`%(asctime)s - %(levelname)s - %(message)s`), to stdout and optionally a file.

use std::fs::{File, OpenOptions};
use std::io::Write;
use std::path::Path;
use std::sync::Mutex;

static FILE: Mutex<Option<File>> = Mutex::new(None);

/// Also append log lines to `path` (Python's FileHandler appends too).
pub fn to_file(path: &Path) -> std::io::Result<()> {
    if let Some(dir) = path.parent().filter(|d| !d.as_os_str().is_empty()) {
        std::fs::create_dir_all(dir)?;
    }
    let f = OpenOptions::new().create(true).append(true).open(path)?;
    *FILE.lock().unwrap() = Some(f);
    Ok(())
}

pub fn line(level: &str, msg: &str) {
    let ts = chrono::Local::now().format("%Y-%m-%d %H:%M:%S,%3f");
    let s = format!("{ts} - {level} - {msg}\n");
    let _ = std::io::stdout().lock().write_all(s.as_bytes());
    if let Some(f) = FILE.lock().unwrap().as_mut() {
        let _ = f.write_all(s.as_bytes());
    }
}

#[macro_export]
macro_rules! info { ($($t:tt)*) => { $crate::log::line("INFO", &format!($($t)*)) } }
#[macro_export]
macro_rules! warn { ($($t:tt)*) => { $crate::log::line("WARNING", &format!($($t)*)) } }
#[macro_export]
macro_rules! error { ($($t:tt)*) => { $crate::log::line("ERROR", &format!($($t)*)) } }
