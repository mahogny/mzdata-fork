//! Compare the Agilent ChemStation reader with the ANDI MS (netCDF) file
//! ChemStation exports for the same run.
//!
//! Usage: chemstation_compare <dir.D | file.MS> [reference.CDF]
//! Requires feature `chemstation`.
//!
//! With a reference: scan count, retention times (to 1 ms), every m/z and
//! abundance (exactly, at 32 bit float precision) are compared, and the
//! reference's total ion current with the sum of each scan's abundances
//! (which is what the ANDI export writes). Without one: the largest
//! relative difference between a scan's stored total ion current and the
//! sum of its stored abundances is reported (they differ by the abundance
//! compression; up to a few percent in weak and SIM scans).
use std::collections::HashMap;

use mzdata::io::chemstation::ChemStationReader;
use mzdata::prelude::*;

/// The non-record variables of a netCDF classic file, as f64.
fn netcdf_variables(b: &[u8]) -> Result<HashMap<String, Vec<f64>>, String> {
    if b.len() < 8 || &b[0..3] != b"CDF" || !matches!(b[3], 1 | 2) {
        return Err("not a netCDF classic file".into());
    }
    let wide = b[3] == 2;
    let numrecs = u32::from_be_bytes(b[4..8].try_into().unwrap()) as usize;
    let mut p = 8usize;
    let u32_at = |p: &mut usize| -> Result<u32, String> {
        let v = b.get(*p..*p + 4).ok_or("truncated header")?;
        *p += 4;
        Ok(u32::from_be_bytes(v.try_into().unwrap()))
    };
    let name = |p: &mut usize| -> Result<String, String> {
        let n = u32_at(p)? as usize;
        let s = b.get(*p..*p + n).ok_or("truncated name")?;
        *p += n.div_ceil(4) * 4;
        Ok(String::from_utf8_lossy(s).to_string())
    };
    let size_of = |t: u32| match t {
        1 | 2 => 1,
        3 => 2,
        4 | 5 => 4,
        _ => 8,
    };
    let skip_atts = |p: &mut usize| -> Result<(), String> {
        let (_tag, n) = (u32_at(p)?, u32_at(p)?);
        for _ in 0..n {
            name(p)?;
            let t = u32_at(p)?;
            let k = u32_at(p)? as usize;
            *p += (k * size_of(t)).div_ceil(4) * 4;
        }
        Ok(())
    };
    // dimensions
    let (_tag, ndims) = (u32_at(&mut p)?, u32_at(&mut p)?);
    let mut dims = Vec::new();
    for _ in 0..ndims {
        name(&mut p)?;
        dims.push(u32_at(&mut p)? as usize);
    }
    skip_atts(&mut p)?;
    let (_tag, nvars) = (u32_at(&mut p)?, u32_at(&mut p)?);
    // (name, type, values per record or in all, begin, vsize, is record)
    let mut vars = Vec::new();
    for _ in 0..nvars {
        let var = name(&mut p)?;
        let nd = u32_at(&mut p)? as usize;
        let ids: Vec<usize> = (0..nd).map(|_| u32_at(&mut p).map(|v| v as usize)).collect::<Result<_, _>>()?;
        skip_atts(&mut p)?;
        let t = u32_at(&mut p)?;
        let vsize = u32_at(&mut p)? as usize;
        let begin = if wide {
            let hi = u32_at(&mut p)? as usize;
            (hi << 32) | u32_at(&mut p)? as usize
        } else {
            u32_at(&mut p)? as usize
        };
        let record = ids.first().is_some_and(|d| dims[*d] == 0);
        let count: usize = ids.iter().filter(|d| dims[**d] != 0).map(|d| dims[*d]).product();
        vars.push((var, t, count, begin, vsize, record));
    }
    let records: Vec<usize> = (0..vars.len()).filter(|i| vars[*i].5).collect();
    // with a single record variable its records are not padded
    let record_size: usize = if records.len() == 1 {
        vars[records[0]].2 * size_of(vars[records[0]].1)
    } else {
        records.iter().map(|i| vars[*i].4).sum()
    };
    let decode = |t: u32, c: &[u8]| match t {
        1 | 2 => c[0] as f64,
        3 => i16::from_be_bytes([c[0], c[1]]) as f64,
        4 => i32::from_be_bytes(c.try_into().unwrap()) as f64,
        5 => f32::from_be_bytes(c.try_into().unwrap()) as f64,
        _ => f64::from_be_bytes(c.try_into().unwrap()),
    };
    let mut out = HashMap::new();
    for (var, t, count, begin, _, record) in vars {
        let s = size_of(t);
        let mut values = Vec::new();
        let (n, stride) = if record { (numrecs, record_size) } else { (1, 0) };
        for r in 0..n {
            let o = begin + r * stride;
            let data = b.get(o..o + count * s).ok_or(format!("variable {var} outside the file"))?;
            values.extend(data.chunks_exact(s).map(|c| decode(t, c)));
        }
        out.insert(var, values);
    }
    Ok(out)
}

fn main() -> std::io::Result<()> {
    let mut args = std::env::args().skip(1);
    let path = args.next().expect("usage: chemstation_compare <dir.D | file.MS> [reference.CDF]");
    let mut ours = ChemStationReader::open_path(&path)?;
    let Some(reference) = args.next() else {
        let (mut n, mut worst) = (0usize, 0.0f64);
        for f in ours.files() {
            for k in 0..f.len() {
                let (_, ab) = f.read_scan(k)?;
                let sum: f64 = ab.iter().map(|v| *v as f64).sum();
                let tic = f.records[k].tic as f64;
                worst = worst.max(if tic > 0.0 { ((sum - tic) / tic).abs() } else { sum });
                n += 1;
            }
        }
        println!("self check: {n} scans in {} files, worst relative TIC difference {worst:.2e}", ours.files().len());
        return Ok(());
    };
    let cdf = netcdf_variables(&std::fs::read(&reference)?).map_err(std::io::Error::other)?;
    let get = |k: &str| cdf.get(k).cloned().unwrap_or_default();
    let (times, counts, index) = (get("scan_acquisition_time"), get("point_count"), get("scan_index"));
    let (masses, intensities, tics) = (get("mass_values"), get("intensity_values"), get("total_intensity"));
    println!("reference: {} scans, {} points; ours: {} scans", times.len(), masses.len(), ours.len());
    let (mut problems, mut points, mut same_points, mut same_tic, mut same_time) = (0usize, 0usize, 0usize, 0usize, 0usize);
    for k in 0..times.len().min(ours.len()) {
        let s = ours.get_spectrum_by_index(k).expect("spectrum");
        let mut issues = Vec::new();
        if (s.start_time() * 60.0 - times[k]).abs() < 1e-3 {
            same_time += 1;
        } else {
            issues.push(format!("time {} vs {}", s.start_time() * 60.0, times[k]));
        }
        let peaks = s.peaks.as_ref().unwrap();
        let (start, n) = (index[k] as usize, counts[k] as usize);
        // the reference may list points in another order
        let mut r: Vec<(f32, f32)> = (start..start + n).map(|i| (masses[i] as f32, intensities[i] as f32)).collect();
        r.sort_by(|a, b| a.0.total_cmp(&b.0));
        let o: Vec<(f32, f32)> = peaks.iter().map(|p| (p.mz as f32, p.intensity)).collect();
        if o.len() != r.len() {
            issues.push(format!("{} points vs {}", o.len(), r.len()));
        } else {
            points += o.len();
            let same = o.iter().zip(&r).filter(|(a, b)| a == b).count();
            same_points += same;
            if same != o.len() {
                issues.push(format!("{} of {} points differ", o.len() - same, o.len()));
            }
        }
        let tic = s.params().iter().find(|p| p.accession == Some(1000285)).and_then(|p| p.value.to_f64().ok());
        // ChemStation's ANDI export writes the sum of the stored
        // abundances; we report the instrument's total ion current
        let sum: f64 = peaks.iter().map(|p| p.intensity as f64).sum();
        if sum == tics[k] {
            same_tic += 1;
        } else {
            issues.push(format!("summed abundance {sum} vs TIC {} (stored TIC {tic:?})", tics[k]));
        }
        if !issues.is_empty() {
            problems += 1;
            if problems <= 10 {
                println!("{}: {}", s.id(), issues.join("; "));
            }
        }
    }
    println!(
        "scans with problems {problems}; times equal {same_time}; points {points}, equal {same_points}; reference TIC equal to summed abundances {same_tic}"
    );
    Ok(())
}
