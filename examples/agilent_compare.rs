//! Compare the Agilent MassHunter reader with a reference mzML of the same data
//! (e.g. ProteoWizard output made with Agilent.s MHDAC).
//!
//! Usage: agilent_compare <dir.d> <reference.mzML> [centroid]
//! Requires feature `agilent`.
//!
//! Every m/z is compared at 32 bit float precision (the reference's storage
//! may be 32 or 64 bit), every intensity exactly; the spectrum id, MS level,
//! polarity and the precursor's isolation target are compared too.
use mzdata::io::agilent::AgilentReader;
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

fn main() -> std::io::Result<()> {
    let mut args = std::env::args().skip(1);
    let dir = args.next().expect("usage: agilent_compare <dir.d> <reference.mzML> [centroid]");
    let reference = args.next().expect("usage: agilent_compare <dir.d> <reference.mzML> [centroid]");
    let centroid = args.next().as_deref() == Some("centroid");

    let mut ours = AgilentReader::open_path(&dir)?;
    ours.set_centroiding(centroid);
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
        if rt != st {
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
    println!(
        "spectra {spectra} with problems {problems}; points {points_total} identical at float32 {same_points}; mode {}",
        if centroid { "peaks preferred" } else { "profile" }
    );
    Ok(())
}
