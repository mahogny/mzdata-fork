//! Check the Bruker BAF reader.
//!
//! Usage: baf_compare <dir.d> [reference.mzML] [centroid]
//! Requires features `bruker_baf` and `bruker_tsf` (for SQLite).
//!
//! Always: reads every spectrum, checks that the line intensities give the
//! sum and maximum stored in each line chunk (accumulated in f32), and that
//! m/z increase.
//!
//! With an `analysis.sqlite` (Bruker's Baf2Sql cache) in the directory:
//! compares retention time, segment, parent, precursor steps, the m/z
//! calibration, the cached sum and maximum intensity and every cached
//! variable, and how the precursor m/z relate to the lines of the parent.
//!
//! With a reference mzML: compares every spectrum's points at 32 bit float
//! precision.
use std::collections::HashMap;
use std::path::Path;

use mzdata::io::baf::{BafFile, BafOptions, BafReader, Calibration, TofReference};
use mzdata::io::MzMLReader;
use mzdata::prelude::*;
use mzdata::spectrum::MultiLayerSpectrum;
use rusqlite::{types::Value, Connection, OpenFlags};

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

fn self_check(baf: &mut BafFile) -> std::io::Result<()> {
    let (mut bad_sum, mut bad_order, mut lines) = (0, 0, 0);
    for i in 0..baf.len() {
        let Some(sum) = baf.line_summary(i)? else { continue };
        let (mz, ints) = baf.line_spectrum(i)?.unwrap();
        lines += 1;
        // accumulated in f32, or (f64 intensities) in f64
        let mut acc = 0f32;
        ints.iter().for_each(|v| acc += v);
        let wide = ints.iter().map(|v| *v as f64).sum::<f64>() as f32;
        let mx = ints.iter().cloned().fold(0f32, f32::max);
        if (acc.to_bits() != sum.sum_intensity.to_bits() && wide.to_bits() != sum.sum_intensity.to_bits()) || mx.to_bits() != sum.max_intensity.to_bits() || sum.count != mz.len() {
            bad_sum += 1;
            if bad_sum <= 5 {
                println!("spectrum {}: sum {acc} vs {}, max {mx} vs {}", baf.spectra[i].id, sum.sum_intensity, sum.max_intensity);
            }
        }
        if mz.windows(2).any(|w| w[1] <= w[0]) {
            bad_order += 1;
        }
    }
    println!("self-check: {} spectra, {lines} line spectra, sum/max mismatches {bad_sum}, m/z not increasing {bad_order}", baf.len());
    Ok(())
}

fn sqlite_check(baf: &mut BafFile, path: &Path) -> Result<(), Box<dyn std::error::Error>> {
    let db = Connection::open_with_flags(path, OpenFlags::SQLITE_OPEN_READ_ONLY)?;
    let mut st = db.prepare("SELECT Id, Rt, Segment, Parent, SumIntensity, MaxIntensity, TransformatorId FROM Spectra ORDER BY Id")?;
    type Row = (u32, f64, u32, Option<u32>, f64, f64, Option<i64>);
    let rows: Vec<Row> = st
        .query_map([], |r| Ok((r.get(0)?, r.get(1)?, r.get(2)?, r.get(3)?, r.get(4)?, r.get(5)?, r.get(6)?)))?
        .collect::<Result<_, _>>()?;
    let trafos: HashMap<i64, Vec<u8>> = db
        .prepare("SELECT Id, Blob FROM Transformators")?
        .query_map([], |r| Ok((r.get(0)?, r.get(1)?)))?
        .collect::<Result<_, _>>()?;
    // reference calibrations, by polarity
    let refs: Vec<(u8, i64)> = db
        .prepare("SELECT k.Polarity, r.TransformatorId FROM ReferenceTransformators r JOIN AcquisitionKeys k ON k.Id = r.AcquisitionKey")?
        .query_map([], |r| Ok((r.get(0)?, r.get(1)?)))?
        .collect::<Result<_, _>>()?;
    for (polarity, t) in refs {
        let mut chunk = vec![0u8; 8];
        chunk.extend_from_slice(&16u32.to_le_bytes());
        chunk.extend_from_slice(&trafos[&t]);
        match TofReference::parse(&chunk) {
            Ok(Some(theirs)) => {
                let ours = baf.references.iter().find(|r| r.polarity == polarity);
                println!("sqlite: reference calibration for polarity {polarity}: {}", if ours == Some(&theirs) { "identical" } else { "DIFFERS" });
            }
            other => println!("sqlite: reference calibration for polarity {polarity} not of kind 0x10002 ({other:?})"),
        }
    }
    let mut steps: HashMap<u32, Vec<f64>> = HashMap::new();
    for r in db.prepare("SELECT TargetSpectrum, Mass FROM Steps ORDER BY TargetSpectrum, Number")?.query_map([], |r| Ok((r.get::<_, u32>(0)?, r.get::<_, f64>(1)?)))? {
        let (t, m) = r?;
        steps.entry(t).or_default().push(m);
    }
    let vars: Vec<(i64, String)> = db
        .prepare("SELECT Variable, PermanentName FROM SupportedVariables")?
        .query_map([], |r| Ok((r.get(0)?, r.get(1)?)))?
        .collect::<Result<_, _>>()?;
    let mut var_st = db.prepare("SELECT Variable, Value FROM Variables WHERE Spectrum = ?")?;

    if rows.len() != baf.len() {
        println!("sqlite: {} spectra vs {} in the BAF", rows.len(), baf.len());
    }
    let index: HashMap<u32, usize> = baf.spectra.iter().enumerate().map(|(i, s)| (s.id, i)).collect();
    let mut last_ms1 = None;
    let (mut bad_meta, mut bad_cal, mut bad_int) = (0, 0, 0);
    let mut var_bad: HashMap<String, (usize, usize)> = HashMap::new();
    let (mut prec_exact, mut prec_ulp, mut prec_far, mut prec_total) = (0, 0, 0, 0);
    let mut parent_lines: Option<(u32, Vec<f64>)> = None;
    for (id, rt, seg, parent, sum, max, trafo) in rows {
        let Some(&i) = index.get(&id) else {
            println!("spectrum {id}: not in the BAF");
            bad_meta += 1;
            continue;
        };
        let rec = baf.spectra[i].clone();
        let my_parent = if rec.precursors.is_empty() { None } else { last_ms1 };
        if rec.precursors.is_empty() {
            last_ms1 = Some(id);
        }
        let my_steps: Vec<f64> = rec.precursors.iter().map(|m| *m as f64).collect();
        let ref_steps = steps.get(&id).cloned().unwrap_or_default();
        if (rec.time_ms as f64 / 1000.0 - rt).abs() > 1e-9 || rec.segment != seg || my_parent != parent || my_steps != ref_steps {
            bad_meta += 1;
            if bad_meta <= 5 {
                println!("spectrum {id}: metadata differs: {} {} {:?} {:?} vs {rt} {seg} {parent:?} {ref_steps:?}", rec.time_ms, rec.segment, my_parent, my_steps);
            }
        }
        if let Some(t) = trafo {
            let blob = &trafos[&t];
            let mut chunk = vec![0u8; 8];
            chunk.extend_from_slice(&16u32.to_le_bytes());
            chunk.extend_from_slice(blob);
            let theirs = Calibration::parse(&chunk).ok();
            // compare the spectrum's own chunk, without the reference
            // calibration and recalibration attached on opening
            let mut ours = rec.calibration.clone();
            if let Some(Calibration::TofCorrected { reference, recalibration, .. }) = &mut ours {
                *reference = None;
                *recalibration = None;
            }
            if theirs != ours {
                bad_cal += 1;
            }
        }
        if let Some((_, ints)) = baf.line_arrays(i)? {
            let mut acc = 0f32;
            ints.iter().for_each(|v| acc += v);
            let mx = ints.iter().cloned().fold(0f32, f32::max);
            if acc as f64 != sum || mx as f64 != max {
                bad_int += 1;
            }
        }
        let theirs: HashMap<i64, Value> = var_st
            .query_map([id], |r| Ok((r.get(0)?, r.get(1)?)))?
            .collect::<Result<_, _>>()?;
        for (vid, name) in &vars {
            let mine = baf.variable(&rec, name).map(|v| v.as_f64());
            let other = match theirs.get(vid) {
                Some(Value::Integer(v)) => Some(*v as f64),
                Some(Value::Real(v)) => Some(*v),
                _ => None,
            };
            let e = var_bad.entry(name.clone()).or_default();
            e.0 += 1;
            if mine != other {
                e.1 += 1;
            }
        }
        // precursors against the lines of the parent spectrum
        if let (Some(p), Some(&m)) = (parent, rec.precursors.last()) {
            if parent_lines.as_ref().map(|x| x.0) != Some(p) {
                let lines = baf.line_spectrum(index[&p])?.map(|x| x.0).unwrap_or_default();
                parent_lines = Some((p, lines));
            }
            let lines = &parent_lines.as_ref().unwrap().1;
            prec_total += 1;
            if let Some(best) = lines.iter().min_by(|a, b| (*a - m as f64).abs().total_cmp(&(*b - m as f64).abs())) {
                let b32 = *best as f32;
                let ulps = (b32.to_bits() as i64 - m.to_bits() as i64).abs();
                match ulps {
                    0 => prec_exact += 1,
                    1 => prec_ulp += 1,
                    _ => prec_far += 1,
                }
            }
        }
    }
    println!("sqlite: metadata mismatches {bad_meta}, calibration mismatches {bad_cal}, sum/max mismatches {bad_int}");
    let mut names: Vec<_> = var_bad.into_iter().collect();
    names.sort();
    for (n, (total, bad)) in names {
        println!("  variable {n}: {bad} of {total} differ");
    }
    println!("precursor m/z vs nearest parent line (f32): {prec_total} precursors, exact {prec_exact}, 1 step {prec_ulp}, further {prec_far}");
    Ok(())
}

fn main() -> std::io::Result<()> {
    let mut args = std::env::args().skip(1);
    let dir = args.next().expect("usage: baf_compare <dir.d> [reference.mzML] [centroid] [acquisition]");
    let mut reference = None;
    let mut centroid = false;
    let mut options = BafOptions::default();
    for a in args {
        if a == "centroid" {
            centroid = true;
        } else if a == "acquisition" {
            options.apply_recalibration = false;
        } else {
            reference = Some(a);
        }
    }
    let mut baf = BafFile::open_with(&dir, &options)?;
    println!("{}: {} spectra, instrument {:?}, acquired {:?}, recalibration state {:?}", baf.path.display(), baf.len(), baf.info.instrument, baf.info.acquired, baf.recalibration_state);
    self_check(&mut baf)?;
    let db = Path::new(&dir).join("analysis.sqlite");
    if db.is_file() {
        sqlite_check(&mut baf, &db).map_err(|e| std::io::Error::other(e.to_string()))?;
    }

    let mut ours = BafReader::with_options(&dir, &options)?;
    ours.centroided = centroid;
    let mut read = 0;
    for s in ours.iter() {
        let _ = s.peaks.as_ref().map(|p| p.len());
        read += 1;
    }
    println!("reader: {read} spectra read");

    if let Some(reference) = reference {
        let reference = MzMLReader::open_path(&reference)?;
        let (mut spectra, mut points_total, mut same_points, mut problems) = (0usize, 0usize, 0usize, 0usize);
        let (mut worst_ppm, mut worst_ulp) = (0f64, 0u32);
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
            let tic = |x: &MultiLayerSpectrum| x.description.get_param_by_accession("MS:1000285").map(|p| p.value.to_f64().unwrap_or(0.0) as f32);
            if tic(&s) != tic(&r) {
                issues.push(format!("TIC {:?} vs {:?}", tic(&s), tic(&r)));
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
                    let (mut dmz, mut dint) = (0f64, 0f32);
                    for ((a, b), (i, j)) in smz.iter().zip(&rmz).zip(sint.iter().zip(&rint)) {
                        dmz = dmz.max(((*a as f32) as f64 / (*b as f32) as f64 - 1.0).abs() * 1e6);
                        dint = dint.max((i - j).abs());
                        worst_ulp = worst_ulp.max(((*a as f32).to_bits() as i64 - (*b as f32).to_bits() as i64).unsigned_abs() as u32);
                    }
                    worst_ppm = worst_ppm.max(dmz);
                    issues.push(format!(
                        "{} of {} points differ (max {dmz:.3e} ppm, intensity {dint})",
                        smz.len() - same,
                        smz.len()
                    ));
                }
            }
            if !issues.is_empty() {
                problems += 1;
                if problems <= 10 || std::env::var_os("BAF_ALL").is_some() {
                    println!("{}: {}", r.id(), issues.join("; "));
                }
            }
        }
        println!("reference: spectra {spectra} with problems {problems}; points {points_total} identical at float32 {same_points}, others at most {worst_ppm:.3e} ppm, {worst_ulp} f32 steps");
    }
    Ok(())
}
