//! Validate a native reader against a reference export of the same run
//! (usually ProteoWizard msconvert mzML made with the vendor library).
//!
//! Usage:
//!   reader_validate [options] <native> <reference.mzML>
//!
//! The native file is opened through the format dispatch (`MZReader`), so
//! every reader compiled in can be checked with the same code. Reference
//! spectra are matched to ours by native id (default) or by index.
//!
//! Checked per spectrum: MS level, polarity, scan start time, signal
//! continuity, the precursor (selected ion m/z and charge, isolation window,
//! activation method and energy), the scan ion mobility, and the peaks
//! (m/z in ppm, intensity relative to the reference). Chromatograms are
//! matched by id and their times and intensities compared.
//!
//! Options:
//!   --match id|index    how to pair spectra (default id)
//!   --mz-ppm X          m/z tolerance in ppm (default 1)
//!   --int-rel X         relative intensity tolerance (default 1e-3)
//!   --rt-tol X          start time tolerance in minutes (default 1e-3)
//!   --im-tol X          ion mobility tolerance (default 1e-4)
//!   --ce-tol X          collision energy tolerance (default 1e-3)
//!   --no-chrom          skip chromatograms
//!   --no-peaks          skip peak comparison
//!   --show N            print the first N problem spectra (default 10)
//!   --tsv PATH          write one row of metrics per reference spectrum
//!   --skip a,b          known gaps: report these checks but do not fail on
//!                       them (ms_level, polarity, rt, continuity,
//!                       precursor_mz, charge, isolation, activation,
//!                       mobility, peaks, chrom)
//!
//! Prints one summary line starting with `RESULT` (key=value fields) and
//! exits with status 1 when any check fails.
use std::io::Write;

use mzdata::io::{MZReader, MzMLReader};
use mzdata::prelude::*;
use mzdata::spectrum::{MultiLayerSpectrum, ScanPolarity};

struct Opts {
    by_index: bool,
    mz_ppm: f64,
    int_rel: f64,
    rt_tol: f64,
    im_tol: f64,
    ce_tol: f64,
    chrom: bool,
    peaks: bool,
    show: usize,
    tsv: Option<String>,
    skip: Vec<String>,
}

fn parse() -> (String, String, Opts) {
    let mut o = Opts {
        by_index: false,
        mz_ppm: 1.0,
        int_rel: 1e-3,
        rt_tol: 1e-3,
        im_tol: 1e-4,
        ce_tol: 1e-3,
        chrom: true,
        peaks: true,
        show: 10,
        tsv: None,
        skip: Vec::new(),
    };
    let mut pos = Vec::new();
    let mut args = std::env::args().skip(1);
    let num = |a: Option<String>, name: &str| -> f64 {
        a.and_then(|v| v.parse().ok()).unwrap_or_else(|| panic!("{name} needs a number"))
    };
    while let Some(a) = args.next() {
        match a.as_str() {
            "--match" => o.by_index = args.next().as_deref() == Some("index"),
            "--mz-ppm" => o.mz_ppm = num(args.next(), &a),
            "--int-rel" => o.int_rel = num(args.next(), &a),
            "--rt-tol" => o.rt_tol = num(args.next(), &a),
            "--im-tol" => o.im_tol = num(args.next(), &a),
            "--ce-tol" => o.ce_tol = num(args.next(), &a),
            "--no-chrom" => o.chrom = false,
            "--no-peaks" => o.peaks = false,
            "--show" => o.show = num(args.next(), &a) as usize,
            "--tsv" => o.tsv = args.next(),
            "--skip" => o.skip.extend(args.next().unwrap_or_default().split(',').map(|v| v.trim().to_string())),
            _ => pos.push(a),
        }
    }
    if pos.len() != 2 {
        eprintln!("usage: reader_validate [options] <native> <reference.mzML>");
        std::process::exit(2);
    }
    let r = pos.pop().unwrap();
    let n = pos.pop().unwrap();
    (n, r, o)
}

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

fn ppm(a: f64, b: f64) -> f64 {
    if b == 0.0 {
        (a - b).abs() * 1e6
    } else {
        ((a - b) / b).abs() * 1e6
    }
}

fn rel(a: f64, b: f64) -> f64 {
    let d = (a - b).abs();
    if b.abs() > 0.0 {
        d / b.abs()
    } else {
        d
    }
}

/// Peak agreement between our points and the reference's.
#[derive(Default, Clone, Copy)]
struct PeakCmp {
    n_ref: usize,
    n_ours: usize,
    /// reference points with one of ours within tolerance
    matched: usize,
    /// matched points whose intensity agrees within tolerance
    same_intensity: usize,
    worst_ppm: f64,
    worst_int: f64,
}

fn compare_peaks(ours: &(Vec<f64>, Vec<f32>), reference: &(Vec<f64>, Vec<f32>), o: &Opts) -> PeakCmp {
    let (omz, oint) = ours;
    let (rmz, rint) = reference;
    let mut c = PeakCmp { n_ref: rmz.len(), n_ours: omz.len(), ..Default::default() };
    // pairwise when the lengths agree; this also handles repeated m/z values
    let pairs: Vec<(usize, usize)> = if omz.len() == rmz.len() {
        (0..rmz.len()).filter(|&i| ppm(omz[i], rmz[i]) <= o.mz_ppm).map(|i| (i, i)).collect()
    } else {
        // greedy nearest neighbour on sorted m/z, each of ours used once
        let mut order: Vec<usize> = (0..omz.len()).collect();
        order.sort_by(|a, b| omz[*a].total_cmp(&omz[*b]));
        let sorted: Vec<f64> = order.iter().map(|i| omz[*i]).collect();
        let mut used = vec![false; sorted.len()];
        let mut out = Vec::new();
        for (ri, &m) in rmz.iter().enumerate() {
            let at = sorted.partition_point(|v| *v < m);
            let mut best: Option<(usize, f64)> = None;
            for k in [at.wrapping_sub(1), at, at + 1] {
                if k < sorted.len() && !used[k] {
                    let d = ppm(sorted[k], m);
                    if d <= o.mz_ppm && best.map_or(true, |(_, bd)| d < bd) {
                        best = Some((k, d));
                    }
                }
            }
            if let Some((k, _)) = best {
                used[k] = true;
                out.push((order[k], ri));
            }
        }
        out
    };
    c.matched = pairs.len();
    for (oi, ri) in pairs {
        let d = ppm(omz[oi], rmz[ri]);
        c.worst_ppm = c.worst_ppm.max(d);
        let r = rel(oint[oi] as f64, rint[ri] as f64);
        c.worst_int = c.worst_int.max(r);
        if r <= o.int_rel {
            c.same_intensity += 1;
        }
    }
    // unmatched pairs in the same-length case still say something about m/z
    if omz.len() == rmz.len() {
        for i in 0..rmz.len() {
            c.worst_ppm = c.worst_ppm.max(ppm(omz[i], rmz[i]));
        }
    }
    c
}

#[derive(Default)]
struct Tally {
    checked: usize,
    failed: usize,
}

impl Tally {
    fn add(&mut self, ok: bool) -> bool {
        self.checked += 1;
        if !ok {
            self.failed += 1;
        }
        ok
    }
}

#[derive(Default)]
struct Totals {
    reference: usize,
    missing: usize,
    ms_level: Tally,
    polarity: Tally,
    rt: Tally,
    continuity: Tally,
    precursor_mz: Tally,
    charge: Tally,
    isolation: Tally,
    activation: Tally,
    mobility: Tally,
    peak_count: Tally,
    peaks_spectra: Tally,
    points_ref: usize,
    points_matched: usize,
    points_same_int: usize,
    worst_ppm: f64,
    worst_int: f64,
    worst_rt: f64,
    chrom: Tally,
    chrom_missing: usize,
}

fn fmt_tally(name: &str, t: &Tally) -> String {
    format!("{name}={}/{}", t.checked - t.failed, t.checked)
}

fn main() -> std::io::Result<()> {
    let (native, reference_path, o) = parse();
    let mut ours = MZReader::open_path(&native)?;
    let mut reference = MzMLReader::open_path(&reference_path)?;
    let mut tsv = match &o.tsv {
        Some(p) => {
            let mut f = std::io::BufWriter::new(std::fs::File::create(p)?);
            writeln!(
                f,
                "id\tindex\tms_level_ref\tms_level\trt_ref\trt\tn_ref\tn_ours\tmatched\tsame_int\tworst_ppm\tworst_int\tissues"
            )?;
            Some(f)
        }
        None => None,
    };

    let mut t = Totals::default();
    let mut shown = 0usize;
    let reference_spectra: Vec<MultiLayerSpectrum> = reference.iter().collect();
    for r in &reference_spectra {
        t.reference += 1;
        let found = if o.by_index { ours.get_spectrum_by_index(r.index()) } else { ours.get_spectrum_by_id(r.id()) };
        let Some(s) = found else {
            t.missing += 1;
            if shown < o.show {
                shown += 1;
                println!("{}: missing", r.id());
            }
            continue;
        };
        let mut issues: Vec<String> = Vec::new();

        if !t.ms_level.add(s.ms_level() == r.ms_level()) {
            issues.push(format!("ms level {} vs {}", s.ms_level(), r.ms_level()));
        }
        if r.polarity() != ScanPolarity::Unknown && !t.polarity.add(s.polarity() == r.polarity()) {
            issues.push(format!("polarity {:?} vs {:?}", s.polarity(), r.polarity()));
        }
        let drt = (s.start_time() - r.start_time()).abs();
        t.worst_rt = t.worst_rt.max(drt);
        if !t.rt.add(drt <= o.rt_tol) {
            issues.push(format!("rt {:.6} vs {:.6}", s.start_time(), r.start_time()));
        }
        if !t.continuity.add(s.signal_continuity() == r.signal_continuity()) {
            issues.push(format!("continuity {:?} vs {:?}", s.signal_continuity(), r.signal_continuity()));
        }

        match (s.precursor(), r.precursor()) {
            (None, None) => {}
            (Some(_), None) => issues.push("precursor present, reference has none".into()),
            (None, Some(_)) => {
                t.precursor_mz.add(false);
                issues.push("precursor missing".into());
            }
            (Some(sp), Some(rp)) => {
                if let Some(ri) = rp.ions.first() {
                    match sp.ions.first() {
                        Some(si) => {
                            if !t.precursor_mz.add(ppm(si.mz, ri.mz) <= o.mz_ppm) {
                                issues.push(format!("precursor m/z {} vs {}", si.mz, ri.mz));
                            }
                            if ri.charge.is_some() && !t.charge.add(si.charge == ri.charge) {
                                issues.push(format!("charge {:?} vs {:?}", si.charge, ri.charge));
                            }
                        }
                        None => {
                            t.precursor_mz.add(false);
                            issues.push("selected ion missing".into());
                        }
                    }
                }
                let (sw, rw) = (&sp.isolation_window, &rp.isolation_window);
                if !rw.target.is_nan() || !rw.lower_bound.is_nan() {
                    let close = |a: f32, b: f32| (a.is_nan() && b.is_nan()) || (a - b).abs() <= 1e-3 * b.abs().max(1.0);
                    let ok = close(sw.target, rw.target)
                        && close(sw.lower_bound, rw.lower_bound)
                        && close(sw.upper_bound, rw.upper_bound);
                    if !t.isolation.add(ok) {
                        issues.push(format!(
                            "isolation {}/{}/{} vs {}/{}/{}",
                            sw.lower_bound, sw.target, sw.upper_bound, rw.lower_bound, rw.target, rw.upper_bound
                        ));
                    }
                }
                let (sa, ra) = (&sp.activation, &rp.activation);
                if ra.method().is_some() || ra.energy != 0.0 {
                    let ok = sa.method() == ra.method() && ((sa.energy - ra.energy).abs() as f64) <= o.ce_tol;
                    if !t.activation.add(ok) {
                        issues.push(format!(
                            "activation {:?} {} vs {:?} {}",
                            sa.method(),
                            sa.energy,
                            ra.method(),
                            ra.energy
                        ));
                    }
                }
            }
        }

        if let Some(rim) = r.ion_mobility() {
            let ok = s.ion_mobility().map_or(false, |v| (v - rim).abs() <= o.im_tol);
            if !t.mobility.add(ok) {
                issues.push(format!("ion mobility {:?} vs {rim}", s.ion_mobility()));
            }
        }

        let mut pc = PeakCmp::default();
        if o.peaks {
            pc = compare_peaks(&points(&s), &points(r), &o);
            t.points_ref += pc.n_ref;
            t.points_matched += pc.matched;
            t.points_same_int += pc.same_intensity;
            t.worst_ppm = t.worst_ppm.max(pc.worst_ppm);
            t.worst_int = t.worst_int.max(pc.worst_int);
            if !t.peak_count.add(pc.n_ref == pc.n_ours) {
                issues.push(format!("points {} vs {}", pc.n_ours, pc.n_ref));
            }
            let ok = pc.matched == pc.n_ref && pc.same_intensity == pc.n_ref;
            if !t.peaks_spectra.add(ok) {
                issues.push(format!(
                    "peaks matched {}/{}, same intensity {}, worst {:.3} ppm, worst intensity {:.2e}",
                    pc.matched, pc.n_ref, pc.same_intensity, pc.worst_ppm, pc.worst_int
                ));
            }
        }

        if !issues.is_empty() && shown < o.show {
            shown += 1;
            println!("{}: {}", r.id(), issues.join("; "));
        }
        if let Some(f) = tsv.as_mut() {
            writeln!(
                f,
                "{}\t{}\t{}\t{}\t{:.6}\t{:.6}\t{}\t{}\t{}\t{}\t{:.4}\t{:.3e}\t{}",
                r.id(),
                r.index(),
                r.ms_level(),
                s.ms_level(),
                r.start_time(),
                s.start_time(),
                pc.n_ref,
                pc.n_ours,
                pc.matched,
                pc.same_intensity,
                pc.worst_ppm,
                pc.worst_int,
                issues.join("; ")
            )?;
        }
    }

    if o.chrom {
        let n = reference.count_chromatograms();
        for i in 0..n {
            let Some(rc) = reference.get_chromatogram_by_index(i) else { continue };
            let Some(sc) = ours.get_chromatogram_by_id(rc.id()) else {
                t.chrom_missing += 1;
                if shown < o.show {
                    shown += 1;
                    println!("chromatogram {}: missing", rc.id());
                }
                continue;
            };
            let (rt, ri) = (rc.time().unwrap_or_default(), rc.intensity().unwrap_or_default());
            let (st, si) = (sc.time().unwrap_or_default(), sc.intensity().unwrap_or_default());
            let ok = rt.len() == st.len()
                && rt.iter().zip(st.iter()).all(|(a, b)| (a - b).abs() <= o.rt_tol)
                && ri.iter().zip(si.iter()).all(|(a, b)| rel(*b as f64, *a as f64) <= o.int_rel);
            if !t.chrom.add(ok) && shown < o.show {
                shown += 1;
                let first = (0..rt.len().min(st.len()))
                    .find(|i| (rt[*i] - st[*i]).abs() > o.rt_tol || rel(si[*i] as f64, ri[*i] as f64) > o.int_rel);
                let detail = match first {
                    Some(i) => format!("first difference at {i}: ({}, {}) vs ({}, {})", st[i], si[i], rt[i], ri[i]),
                    None => "lengths differ".to_string(),
                };
                println!("chromatogram {}: {} points vs {}; {detail}", rc.id(), st.len(), rt.len());
            }
        }
    }

    let checks: [(&str, &Tally); 11] = [
        ("ms_level", &t.ms_level),
        ("polarity", &t.polarity),
        ("rt", &t.rt),
        ("continuity", &t.continuity),
        ("precursor_mz", &t.precursor_mz),
        ("charge", &t.charge),
        ("isolation", &t.isolation),
        ("activation", &t.activation),
        ("mobility", &t.mobility),
        ("peaks", &t.peaks_spectra),
        ("chrom", &t.chrom),
    ];
    let failed = t.missing
        + if o.skip.iter().any(|v| v == "chrom") { 0 } else { t.chrom_missing }
        + checks.iter().filter(|(n, _)| !o.skip.iter().any(|v| v == n)).map(|(_, x)| x.failed).sum::<usize>();
    println!(
        "RESULT status={} native={} reference={} spectra={} missing={} {} {} {} {} {} {} {} {} {} {} {} points_matched={}/{} points_same_intensity={}/{} worst_ppm={:.4} worst_int_rel={:.3e} worst_rt={:.2e} {} chrom_missing={} skipped={}",
        if failed == 0 { "PASS" } else { "FAIL" },
        native,
        reference_path,
        t.reference,
        t.missing,
        fmt_tally("ms_level", &t.ms_level),
        fmt_tally("polarity", &t.polarity),
        fmt_tally("rt", &t.rt),
        fmt_tally("continuity", &t.continuity),
        fmt_tally("precursor_mz", &t.precursor_mz),
        fmt_tally("charge", &t.charge),
        fmt_tally("isolation", &t.isolation),
        fmt_tally("activation", &t.activation),
        fmt_tally("mobility", &t.mobility),
        fmt_tally("peak_count", &t.peak_count),
        fmt_tally("peaks", &t.peaks_spectra),
        t.points_matched,
        t.points_ref,
        t.points_same_int,
        t.points_ref,
        t.worst_ppm,
        t.worst_int,
        t.worst_rt,
        fmt_tally("chrom", &t.chrom),
        t.chrom_missing,
        if o.skip.is_empty() { "-".to_string() } else { o.skip.join(",") },
    );
    if failed > 0 {
        std::process::exit(1);
    }
    Ok(())
}
