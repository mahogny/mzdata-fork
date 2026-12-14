//! TOF mass calibration of Agilent TOF and Q-TOF data.
//!
//! Flight times $t$ are converted to m/z with two steps, a `Traditional`
//! step with coefficients $A, T_0$ and a `Polynomial` step with values
//! $t_{min}, t_{max}, c_0, \ldots$:
//!
//! $$ m/z = (A (t - T_0))^2 - \sum_j c_j \, \mathrm{clamp}(t, t_{min}, t_{max})^{p_j} $$
//!
//! where the powers $p_j$ are the set bits of the polynomial step's
//! `ValueUseFlags`, lowest first. `DefaultMassCal.xml` holds the
//! calibrations named by the scan records' `CalibrationID`; `MSMassCal.bin`,
//! when present, holds one calibration per scan (header of 72 bytes, then
//! records of an `i32` coefficient count, 10, and 10 `f64`: $A, T_0$ and the
//! 8 polynomial values). The per-scan records carry the instrument's
//! reference mass correction and are what Agilent's own reader applies.
use std::collections::HashMap;
use std::io;
use std::path::Path;

use super::xml;

fn invalid(msg: impl Into<String>) -> io::Error {
    io::Error::new(io::ErrorKind::InvalidData, msg.into())
}

/// The polynomial step: $t_{min}$, $t_{max}$ and (power, coefficient) terms.
#[derive(Debug, Clone, PartialEq)]
pub struct PolynomialStep {
    pub t_min: f64,
    pub t_max: f64,
    pub terms: Vec<(i32, f64)>,
}

#[derive(Debug, Clone, PartialEq)]
pub struct TofCalibration {
    pub a: f64,
    pub t0: f64,
    pub polynomial: Option<PolynomialStep>,
}

impl TofCalibration {
    pub fn mz(&self, t: f64) -> f64 {
        let r = self.a * (t - self.t0);
        let mut mz = r * r;
        if let Some(poly) = &self.polynomial {
            let tc = t.clamp(poly.t_min, poly.t_max);
            let mut s = 0.0;
            for (p, c) in &poly.terms {
                s += c * tc.powf(*p as f64);
            }
            mz -= s;
        }
        mz
    }

    fn with_polynomial(a: f64, t0: f64, flags: u32, values: &[f64]) -> Self {
        let polynomial = if values.len() >= 2 {
            let powers = (0..32).filter(|b| flags >> b & 1 == 1);
            let terms: Vec<(i32, f64)> = powers.zip(values[2..].iter().copied()).collect();
            Some(PolynomialStep { t_min: values[0], t_max: values[1], terms })
        } else {
            None
        };
        Self { a, t0, polynomial }
    }
}

/// A `DefaultMassCal.xml` entry before it is combined with a per-scan record.
#[derive(Debug, Clone)]
struct DefaultCalibration {
    traditional: [f64; 2],
    polynomial_flags: u32,
    polynomial: Vec<f64>,
}

/// The calibrations of a run.
#[derive(Debug, Clone)]
pub struct Calibrations {
    defaults: HashMap<i64, DefaultCalibration>,
    per_scan: Vec<Option<[f64; 10]>>,
}

impl Calibrations {
    /// Load `DefaultMassCal.xml` and, when given, `MSMassCal.bin`.
    pub fn load(default_xml: &Path, per_scan_bin: Option<&Path>, n_scans: usize) -> io::Result<Self> {
        let root = xml::parse_file(default_xml)?;
        let mut entries = Vec::new();
        root.descendants("DefaultCalibration", &mut entries);
        let mut defaults = HashMap::new();
        for e in entries {
            let id: i64 = e
                .attr("DefaultCalibrationID")
                .and_then(|v| v.trim().parse().ok())
                .ok_or_else(|| invalid("DefaultMassCal.xml: calibration without id"))?;
            let mut steps = Vec::new();
            e.descendants("Step", &mut steps);
            let mut traditional = None;
            let mut polynomial = None;
            for s in steps {
                let mut values = Vec::new();
                s.descendants("Value", &mut values);
                let mut values: Vec<(i64, f64)> = values
                    .iter()
                    .map(|v| {
                        let n = v.attr("Number").and_then(|n| n.trim().parse().ok()).unwrap_or(0);
                        v.text.trim().parse::<f64>().map(|x| (n, x)).map_err(|_| invalid("DefaultMassCal.xml: bad value"))
                    })
                    .collect::<io::Result<_>>()?;
                values.sort_by_key(|v| v.0);
                let values: Vec<f64> = values.into_iter().map(|v| v.1).collect();
                let flags: u32 = s.child_text("ValueUseFlags").and_then(|v| v.parse().ok()).unwrap_or(0);
                match s.child_text("CalibrationFormula") {
                    Some("Traditional") if values.len() == 2 => traditional = Some([values[0], values[1]]),
                    Some("Polynomial") => polynomial = Some((flags, values)),
                    other => {
                        return Err(io::Error::new(
                            io::ErrorKind::Unsupported,
                            format!("DefaultMassCal.xml: unsupported calibration step {other:?} with {} values", values.len()),
                        ))
                    }
                }
            }
            let traditional = traditional.ok_or_else(|| invalid("DefaultMassCal.xml: no Traditional step"))?;
            let (polynomial_flags, polynomial) = polynomial.unwrap_or((0, Vec::new()));
            defaults.insert(id, DefaultCalibration { traditional, polynomial_flags, polynomial });
        }

        let mut per_scan = Vec::new();
        if let Some(p) = per_scan_bin {
            let b = std::fs::read(p)?;
            if b.len() >= 72 && (b.len() - 72) % 84 == 0 && (b.len() - 72) / 84 == n_scans {
                for rec in b[72..].as_chunks::<84>().0 {
                    let n = i32::from_le_bytes(rec[0..4].try_into().unwrap());
                    if n == 10 {
                        let mut c = [0.0; 10];
                        for (k, v) in c.iter_mut().enumerate() {
                            *v = f64::from_le_bytes(rec[4 + 8 * k..12 + 8 * k].try_into().unwrap());
                        }
                        per_scan.push(Some(c));
                    } else {
                        per_scan.push(None);
                    }
                }
            } else {
                log::warn!(
                    "{}: {} bytes do not hold one calibration per scan ({n_scans}); using DefaultMassCal.xml",
                    p.display(),
                    b.len()
                );
            }
        }
        Ok(Self { defaults, per_scan })
    }

    /// The calibration of the scan at position `index` with the record's
    /// `CalibrationID`.
    pub fn for_scan(&self, index: usize, calibration_id: Option<i64>) -> Option<TofCalibration> {
        let id = calibration_id.unwrap_or(1);
        let default = self.defaults.get(&id).or_else(|| {
            if self.defaults.len() == 1 {
                self.defaults.values().next()
            } else {
                None
            }
        })?;
        if let Some(Some(c)) = self.per_scan.get(index) {
            return Some(TofCalibration::with_polynomial(c[0], c[1], default.polynomial_flags, &c[2..]));
        }
        Some(TofCalibration::with_polynomial(
            default.traditional[0],
            default.traditional[1],
            default.polynomial_flags,
            &default.polynomial,
        ))
    }
}
