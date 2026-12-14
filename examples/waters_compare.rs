//! Compare the Waters MassLynx reader with a reference mzML of the same data
//! (e.g. ProteoWizard output made with MassLynx).
//!
//! Usage: waters_compare <dir.raw> <reference.mzML> [centroid]
//! Requires feature `agilent`.
//!
//! Every m/z is compared at 32 bit float precision (the reference's storage
//! may be 32 or 64 bit), every intensity exactly; the spectrum id, MS level,
//! polarity and the precursor's isolation target are compared too.
use mzdata::io::waters::WatersReader;
use mzdata::io::MzMLReader;
use mzdata::prelude::*;
use mzdata::spectrum::MultiLayerSpectrum;

fn points(s: &MultiLayerSpectrum) -> (Vec<f64>, Vec<f32>) {
    if let Some(p) = &s.peaks {
        (p.iter().map(|p| p.mz).collect(), p.iter().map(|p| p.intensity).collect())
    } else if let Some(a) = &s.arrays {
        (
            a.mzs().map(|v| v.to_vec()).unwrap_or_default(),
            a.intensities().map(|v| v.to_vec()).unwrap_or_default(),
        )
    } else {
        Default::default()
    }
}

/// Without a reference: compare each scan's summed intensity with the total
/// ion current stored in the index.
fn self_check(dir: &str) -> std::io::Result<()> {
    let mut reader = WatersReader::open_path(dir)?;
    let (mut n, mut bad, mut points) = (0usize, 0usize, 0usize);
    let mut worst = 0.0f64;
    let functions: Vec<(usize, usize)> = reader
        .waters()
        .functions
        .iter()
        .enumerate()
        .filter(|(_, f)| {
            // the stored TIC of lock mass reference scans is not the sum of
            // their points
            matches!(f.width, 6 | 8 | 12) && !f.ion_mobility && !f.info.lock_mass && f.info.ms_kind().is_some()
        })
        .map(|(i, f)| (i, f.scans.len()))
        .collect();
    for (fi, count) in functions {
        for s in 0..count {
            let raw = reader.waters_mut();
            let tic = raw.functions[fi].scans[s].tic as f64;
            let (_, ints) = raw.functions[fi].read_scan(s)?;
            points += ints.len();
            let sum: f64 = ints.iter().map(|v| *v as f64).sum();
            let rel = if tic.abs() > 0.0 { ((sum - tic) / tic).abs() } else { sum.abs() };
            worst = worst.max(rel);
            n += 1;
            if rel > 1e-3 {
                bad += 1;
                if bad <= 10 {
                    println!("function {} scan {}: sum {sum} vs stored TIC {tic}", raw.functions[fi].info.number, s + 1);
                }
            }
        }
    }
    println!("self check: scans {n}, points {points}, TIC mismatches above 1e-3: {bad}, worst relative {worst:.2e}; spectra {}", reader.len());
    Ok(())
}

fn main() -> std::io::Result<()> {
    let mut args = std::env::args().skip(1);
    let dir = args.next().expect("usage: waters_compare <dir.raw> <reference.mzML> [centroid]");
    let Some(reference) = args.next() else {
        return self_check(&dir);
    };
    let centroid = args.next().as_deref() == Some("centroid");

    let mut ours = WatersReader::open_path(&dir)?;
    let reference_path = reference.clone();
    let reference = MzMLReader::open_path(&reference)?;

    let (mut spectra, mut points_total, mut same_points) = (0usize, 0usize, 0usize);
    let mut problems = 0usize;
    for r in reference {
        spectra += 1;
        let Some(s) = ours.get_spectrum_by_id(r.id()) else {
            println!("{}: missing", r.id());
            problems += 1;
            continue;
        };
        let mut issues = Vec::new();
        if s.ms_level() != r.ms_level() {
            issues.push(format!("ms level {} vs {}", s.ms_level(), r.ms_level()));
        }
        if s.polarity() != r.polarity() {
            issues.push(format!("polarity {:?} vs {:?}", s.polarity(), r.polarity()));
        }
        let (rt, st) = (r.precursor().map(|p| p.isolation_window.target), s.precursor().map(|p| p.isolation_window.target));
        // the reference writes the target with 6 significant digits
        let close = match (rt, st) {
            (Some(a), Some(b)) => ((a - b) / a).abs() < 5e-6,
            (a, b) => a == b,
        };
        if !close {
            issues.push(format!("isolation target {st:?} vs {rt:?}"));
        }
        let ((smz, sint), (rmz, rint)) = (points(&s), points(&r));
        if smz.len() != rmz.len() {
            issues.push(format!("{} points vs {}", smz.len(), rmz.len()));
        } else {
            points_total += smz.len();
            let same = smz
                .iter()
                .zip(&rmz)
                .zip(sint.iter().zip(&rint))
                .filter(|((a, b), (i, j))| (**a as f32).to_bits() == (**b as f32).to_bits() && i.to_bits() == j.to_bits())
                .count();
            same_points += same;
            if same != smz.len() {
                issues.push(format!("{} of {} points differ", smz.len() - same, smz.len()));
            }
        }
        if !issues.is_empty() {
            problems += 1;
            if problems <= 10 {
                println!("{}: {}", r.id(), issues.join("; "));
            }
        }
    }
    // chromatograms other than the TIC (which the reference sums over all
    // functions, MRM included)
    let mut reference = MzMLReader::open_path(&reference_path)?;
    let (mut chroms, mut chrom_problems) = (0usize, 0usize);
    for k in 0..reference.count_chromatograms() {
        let Some(r) = reference.get_chromatogram_by_index(k) else { continue };
        if r.id() == "TIC" {
            continue;
        }
        chroms += 1;
        let Some(c) = ours.get_chromatogram_by_id(r.id()) else {
            chrom_problems += 1;
            if chrom_problems <= 10 {
                println!("chromatogram {}: missing", r.id());
            }
            continue;
        };
        let (rt, ri) = (r.time().map(|v| v.to_vec()).unwrap_or_default(), r.intensity().map(|v| v.to_vec()).unwrap_or_default());
        let (ct, ci) = (c.time().map(|v| v.to_vec()).unwrap_or_default(), c.intensity().map(|v| v.to_vec()).unwrap_or_default());
        let same = rt.len() == ct.len()
            && rt.iter().zip(&ct).all(|(a, b)| (*a as f32) == (*b as f32))
            && ri.iter().zip(&ci).all(|(a, b)| a.to_bits() == b.to_bits());
        if !same {
            chrom_problems += 1;
            if chrom_problems <= 10 {
                println!("chromatogram {}: {} vs {} points, first {:?} vs {:?}", r.id(), ct.len(), rt.len(), ci.first(), ri.first());
            }
        }
    }
    println!("chromatograms {chroms} with problems {chrom_problems}");
    println!(
        "spectra {spectra} with problems {problems}; points {points_total} identical at float32 {same_points}; mode {}",
        if centroid { "peaks preferred" } else { "profile" }
    );
    Ok(())
}
