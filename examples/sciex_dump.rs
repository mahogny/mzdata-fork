//! Print the structure of a legacy SCIEX `.wiff` file: experiments,
//! calibration and the first `Idx` records.
//!
//! Usage: sciex_dump <file.wiff> [records]
use mzdata::io::sciex::{decode_block, WiffFile};

fn main() -> std::io::Result<()> {
    let mut args = std::env::args().skip(1);
    let path = args.next().expect("usage: sciex_dump <file.wiff> [records]");
    let n: usize = args.next().and_then(|v| v.parse().ok()).unwrap_or(10);
    let mut wiff = WiffFile::open(&path)?;
    println!("scan file: {}", wiff.scan_path.display());
    for s in wiff.samples.clone() {
        println!("sample {}: {} records, calibration {:?}", s.number, s.records.len(), s.calibration);
        for (i, e) in s.experiments.iter().enumerate() {
            println!("  experiment {}: {:?} step {} window {}-{} positive {:?}", i + 1, e.kind, e.step, e.scan_low, e.scan_high, e.positive());
        }
        for (i, r) in s.records.iter().enumerate().filter(|(_, r)| r.size > 0).take(n) {
            let (c, e) = s.cycle_experiment(i);
            let b = decode_block(&wiff.read_block(r)?)?;
            println!(
                "  record {i} cycle {c} experiment {e}: offset {} size {} time {:.3} min tic {} points {} start {} precursor {:?}",
                r.offset, r.size, r.time_ms / 60000.0, r.tic, b.points.len(), b.start, s.precursor_mz(c, e)
            );
        }
    }
    Ok(())
}
