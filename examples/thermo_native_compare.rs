//! Compare the native Thermo reader with the .NET RawFileReader backend.
//!
//! Usage: thermo_native_compare <file.raw> [max_scans]
//! Requires features `thermo` and `thermo_native`.
//!
//! A scan is "identical" when every m/z and intensity matches bitwise, and
//! "within tolerance" when intensities match bitwise and every m/z is within
//! `MZ_TOL`. The native reader converts FT profile data with each scan's own
//! mass calibration, while RawFileReader can substitute the calibration of a
//! near-identical earlier scan event, which gives m/z differences of the
//! order of 1e-7 in a few percent of FT profile scans.
use mzdata::io::thermo_native::raw::RawFile;
use mzdata::io::ThermoRawReader;
use mzdata::prelude::*;

/// Accepted absolute m/z difference (about 3 ppb at m/z 350).
const MZ_TOL: f64 = 1e-6;

fn main() -> std::io::Result<()> {
    let mut args = std::env::args().skip(1);
    let path = args.next().expect("usage: thermo_native_compare <file.raw> [max_scans]");
    let max: usize = args.next().map(|s| s.parse().unwrap()).unwrap_or(usize::MAX);

    let t = std::time::Instant::now();
    let native = RawFile::open_path(&path)?;
    let t_open_native = t.elapsed();
    let t = std::time::Instant::now();
    let mut reference = ThermoRawReader::open_path(&path)?;
    let t_open_ref = t.elapsed();

    let n = native.num_scans();
    println!("file {path}");
    println!("revision {} scans native {} reference {}", native.preamble.revision, n, reference.len());
    println!("open time native {:?} reference {:?}", t_open_native, t_open_ref);

    // THERMO_CAL_DEDUP=1: emulate (approximately) RawFileReader's
    // de-duplication of trailer scan events, which compares mass calibrators
    // with an absolute tolerance of 0.01 and so can substitute the
    // calibrators of an earlier, near-identical event.
    let dedup = std::env::var("THERMO_CAL_DEDUP").map(|v| v == "1").unwrap_or(false);
    let mut canonical_cal: Vec<Vec<f64>> = Vec::new();
    if dedup {
        let evs = &native.ms().unwrap().ms.as_ref().unwrap().trailer_scan_events;
        let mut groups: std::collections::HashMap<String, Vec<Vec<f64>>> = Default::default();
        for ev in evs {
            let mut e = ev.clone();
            e.mass_calibrators.clear();
            let g = groups.entry(format!("{e:?}")).or_default();
            let c = &ev.mass_calibrators;
            let hit = g.iter().find(|u| u.len() == c.len() && u.iter().zip(c).all(|(a, b)| (a - b).abs() < 0.01)).cloned();
            let chosen = match hit {
                Some(u) => u,
                None => {
                    g.push(c.clone());
                    c.clone()
                }
            };
            canonical_cal.push(chosen);
        }
    }

    let first = native.first_scan();
    let mut n_ok = 0usize;
    let mut n_tol = 0usize;
    let mut n_bad = 0usize;
    let mut n_err = 0usize;
    let mut max_mz_diff = 0f64;
    let mut max_int_rel = 0f64;
    let mut t_native = std::time::Duration::ZERO;
    let mut t_ref = std::time::Duration::ZERO;
    let mut layouts = std::collections::BTreeMap::<u32, usize>::new();
    for i in 0..n.min(max) {
        let scan = first + i as i32;
        let layout = native.scan_index(scan)?.packet_layout();
        *layouts.entry(layout).or_default() += 1;
        let t = std::time::Instant::now();
        let pts = if dedup && layout == 21 {
            let idx = native.scan_index(scan)?;
            let ev = native.scan_event(scan)?;
            let msd = native.ms().unwrap().ms.as_ref().unwrap();
            let from_trailer = idx.scan_type_index == -1 || {
                let t = &msd.segments[idx.segment()][idx.event()];
                t.info.is_custom != 0 || t.info.dependent_data == 1
            };
            let cal = if from_trailer { canonical_cal[idx.trailer_offset as usize].clone() } else { ev.mass_calibrators.clone() };
            native.advanced_packet(scan).and_then(|p| p.unwrap().ft_profile(&cal))
        } else {
            native.scan_points(scan)
        };
        t_native += t.elapsed();
        let t = std::time::Instant::now();
        let spec = reference.get_spectrum_by_index(i).expect("reference spectrum");
        let (rmz, rint): (Vec<f64>, Vec<f32>) = match (&spec.peaks, &spec.arrays) {
            (Some(peaks), _) => peaks.iter().map(|p| (p.mz, p.intensity)).unzip(),
            (None, Some(arrays)) => (
                arrays.mzs().expect("mz").to_vec(),
                arrays.intensities().expect("intensity").to_vec(),
            ),
            (None, None) => (Vec::new(), Vec::new()),
        };
        let ref_is_peaks = spec.peaks.is_some();
        t_ref += t.elapsed();
        let pts = match pts {
            Ok(mut p) if ref_is_peaks => {
                // the reference stores centroids in an m/z sorted peak set
                let mut v: Vec<(f64, f64)> = p.mz.iter().copied().zip(p.intensity.iter().copied()).collect();
                v.sort_by(|a, b| a.0.total_cmp(&b.0));
                p.mz = v.iter().map(|x| x.0).collect();
                p.intensity = v.iter().map(|x| x.1).collect();
                p
            }
            Ok(p) => p,
            Err(e) => {
                if n_err < 5 {
                    println!("scan {scan}: native error: {e}");
                }
                n_err += 1;
                continue;
            }
        };
        let rt_native = native.scan_index(scan)?.start_time;
        let rt_ref = spec.start_time();
        let mut bad = pts.mz.len() != rmz.len() || (rt_native - rt_ref).abs() > 1e-9;
        let mut inexact = false;
        if !bad {
            for k in 0..rmz.len() {
                let dm = (pts.mz[k] - rmz[k]).abs();
                // reference intensities are f32
                let ni = pts.intensity[k] as f32 as f64;
                let ri = rint[k] as f64;
                let di = if ri.abs() > 0.0 { (ni - ri).abs() / ri.abs() } else { ni.abs() };
                max_mz_diff = max_mz_diff.max(dm);
                max_int_rel = max_int_rel.max(di);
                if dm > MZ_TOL || di > 0.0 {
                    bad = true;
                } else if dm > 0.0 {
                    inexact = true;
                }
            }
        }
        if bad {
            if n_bad < 5 {
                println!(
                    "scan {scan} layout {layout}: native n={} reference n={} rt {} vs {}",
                    pts.mz.len(),
                    rmz.len(),
                    rt_native,
                    rt_ref
                );
                for k in 0..3.min(pts.mz.len()).min(rmz.len()) {
                    println!("    {:.10} {:.4}  |  {:.10} {:.4}", pts.mz[k], pts.intensity[k], rmz[k], rint[k]);
                }
            }
            n_bad += 1;
        } else if inexact {
            n_tol += 1;
        } else {
            n_ok += 1;
        }
    }
    println!("packet layouts {:?}", layouts);
    println!(
        "identical {n_ok} within-tolerance {n_tol} differing {n_bad} native errors {n_err}; max |dmz| {max_mz_diff:e} max rel dI {max_int_rel:e}"
    );
    println!("decode time native {:?} reference {:?}", t_native, t_ref);
    Ok(())
}
