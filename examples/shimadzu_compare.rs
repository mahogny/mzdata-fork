//! Compare the Shimadzu `.lcd` reader with a reference mzML of the same data
//! (ProteoWizard or LabSolutions output, both made with the vendor library).
//!
//! Usage: shimadzu_compare <file.lcd> <reference.mzML> [centroid] [digits]
//! Requires feature `shimadzu`.
//!
//! The vendor library rounds m/z values: ProteoWizard to 4 decimals (then
//! stored as 32 bit floats), LabSolutions to 9. Each of our m/z values is
//! rounded to `digits` decimals (default 4) and compared at 32 bit float
//! precision for 4 digits, 64 bit otherwise; intensities are compared
//! exactly. Spectrum id, MS level, polarity and the precursor m/z are
//! compared too. SRM chromatograms are matched by id; their times and
//! intensities are compared at 32 bit precision.
use mzdata::io::shimadzu::ShimadzuReader;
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
    let usage = "usage: shimadzu_compare <file.lcd> <reference.mzML> [centroid] [digits]";
    let path = args.next().expect(usage);
    let reference_path = args.next().expect(usage);
    let rest: Vec<String> = args.collect();
    let centroid = rest.iter().any(|a| a == "centroid");
    let digits: i32 = rest.iter().find_map(|a| a.parse().ok()).unwrap_or(4);
    let scale = 10f64.powi(digits);
    let round = |v: f64| (v * scale).round() / scale;

    let mut ours = ShimadzuReader::open_path(&path)?;
    ours.centroided = centroid;
    let reference = MzMLReader::open_path(&reference_path)?;

    let (mut spectra, mut points_total, mut same_mz, mut close_mz, mut same_int) = (0usize, 0usize, 0usize, 0usize, 0usize);
    let mut problems = 0usize;
    let mut worst_mz = 0.0f64;
    let mut worst_prec = 0.0f64;
    for r in reference {
        spectra += 1;
        let Some(s) = ours.get_spectrum_by_id(r.id()) else {
            problems += 1;
            if problems <= 10 {
                println!("{}: missing", r.id());
            }
            continue;
        };
        let mut issues = Vec::new();
        if s.ms_level() != r.ms_level() {
            issues.push(format!("ms level {} vs {}", s.ms_level(), r.ms_level()));
        }
        if s.polarity() != r.polarity() {
            issues.push(format!("polarity {:?} vs {:?}", s.polarity(), r.polarity()));
        }
        let rp = r.precursor().and_then(|p| p.ions.first().map(|i| i.mz));
        let sp = s.precursor().and_then(|p| p.ions.first().map(|i| i.mz));
        match (rp, sp) {
            (Some(a), Some(b)) => worst_prec = worst_prec.max((a - b).abs()),
            (None, None) => {}
            (a, b) => issues.push(format!("precursor {b:?} vs {a:?}")),
        }
        let ((smz, sint), (rmz, rint)) = (points(&s), points(&r));
        if smz.len() != rmz.len() {
            issues.push(format!("{} points vs {}", smz.len(), rmz.len()));
        } else {
            points_total += smz.len();
            let mut bad = 0;
            for ((a, b), (i, j)) in smz.iter().zip(&rmz).zip(sint.iter().zip(&rint)) {
                let a = round(*a);
                let same = if digits <= 4 { (a as f32).to_bits() == (*b as f32).to_bits() } else { a == *b };
                same_mz += same as usize;
                let d = (a - b).abs();
                worst_mz = worst_mz.max(d);
                close_mz += (same || d <= 1.5 / scale) as usize;
                same_int += (i.to_bits() == j.to_bits()) as usize;
                bad += (!(same || d <= 1.5 / scale) || i.to_bits() != j.to_bits()) as usize;
            }
            if bad > 0 {
                issues.push(format!("{bad} of {} points differ", smz.len()));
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
        "spectra {spectra}, with problems {problems}; points {points_total}: m/z equal after rounding {same_mz}, \
         within one unit of the last digit {close_mz} (worst {worst_mz:.3e}), intensity equal {same_int}; \
         worst precursor difference {worst_prec:.3e}"
    );

    let mut reference = MzMLReader::open_path(&reference_path)?;
    let (mut chroms, mut chrom_same, mut chrom_problems) = (0usize, 0usize, 0usize);
    if reference.count_chromatograms() == 0 {
        // a non-indexed mzML: find each chromatogram's offset
        let bytes = std::fs::read(&reference_path)?;
        let tag = b"<chromatogram ";
        for (off, w) in bytes.windows(tag.len()).enumerate() {
            if w != tag {
                continue;
            }
            let end = off + bytes[off..].iter().position(|b| *b == b'>').unwrap_or(0);
            let head = String::from_utf8_lossy(&bytes[off..end]);
            if let Some(id) = head.split(" id=\"").nth(1).and_then(|r| r.split('"').next()) {
                reference.chromatogram_index.insert(id.to_string(), off as u64);
            }
        }
    }
    let refs: Vec<_> = reference.iter_chromatograms().collect();
    for r in refs {
        if !r.id().starts_with("SRM") {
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
            && ri.len() == ci.len()
            && rt.iter().zip(&ct).all(|(a, b)| (*a as f32) == (*b as f32))
            && ri.iter().zip(&ci).all(|(a, b)| a.to_bits() == b.to_bits());
        if same {
            chrom_same += 1;
        } else {
            chrom_problems += 1;
            if chrom_problems <= 10 {
                println!("chromatogram {}: {} points vs {}, values differ", r.id(), ct.len(), rt.len());
            }
        }
    }
    println!("SRM chromatograms {chroms}, identical {chrom_same}; ours in total {}", ours.count_chromatograms());
    Ok(())
}
