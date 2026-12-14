//! Conversion of TSF time-of-flight sample indices to m/z.
//!
//! A row of the `MzCalibration` table describes the flight time of an ion as
//! a function of its m/z, with a temperature compensation using the frame's
//! two temperature readings. With `tof = index * timebase + delay`,
//!
//! $$ tof = c_0 + \sqrt{10^{12} / (c_1 f)} \sqrt{m} + \frac{c_2}{f} m,
//! \quad f = 1 + \frac{dC_1 (T_1 - t_1) + dC_2 (T_2 - t_2)}{10^6} $$
//!
//! where $T_1, T_2$ are the calibration's reference temperatures and
//! $t_1, t_2$ those of the frame. This is solved for $\sqrt{m}$.
//!
//! Model type 2 adds a polynomial correction $P$ in m/z, valid on
//! `[C5, C6]` with `C7` coefficients `C8..`: inside the range
//! $m \leftarrow m - P(m)$; outside it the correction at the nearest edge
//! $e$ fades out as $P(e) \exp(-(m - e)^2)$ (m/z in Th). Its `C3` and `C4`
//! columns repeat `C0` and `C2`.
//!
//! Both models were checked against Bruker's own conversion (ProteoWizard
//! output made with the TIMS SDK): identical at 32 bit float precision for
//! every line and profile point of the available test files.

use std::io;

/// One row of the `MzCalibration` table.
#[derive(Debug, Clone, PartialEq)]
pub struct MzCalibration {
    pub id: i64,
    pub model_type: i64,
    pub digitizer_timebase: f64,
    pub digitizer_delay: f64,
    pub t1: f64,
    pub t2: f64,
    pub dc1: f64,
    pub dc2: f64,
    pub c0: f64,
    pub c1: f64,
    pub c2: f64,
    /// Model type 2 only.
    pub correction: Option<MzCorrection>,
}

/// The polynomial m/z correction of model type 2.
pub use crate::io::bruker_tof::MzCorrection;
use crate::io::bruker_tof::{temperature_factor, TofQuadratic};

fn unsupported(msg: String) -> io::Error {
    io::Error::new(io::ErrorKind::Unsupported, msg)
}

impl MzCalibration {
    /// Build from the columns of a row, by name. Only the layouts that were
    /// validated are accepted.
    pub fn from_columns(get: impl Fn(&str) -> Option<f64>) -> io::Result<Self> {
        let req = |name: &str| {
            get(name).ok_or_else(|| io::Error::new(io::ErrorKind::InvalidData, format!("MzCalibration.{name} missing")))
        };
        let model_type = req("ModelType")? as i64;
        let mut cal = Self {
            id: req("Id")? as i64,
            model_type,
            digitizer_timebase: req("DigitizerTimebase")?,
            digitizer_delay: req("DigitizerDelay")?,
            t1: req("T1")?,
            t2: req("T2")?,
            dc1: req("dC1")?,
            dc2: req("dC2")?,
            c0: req("C0")?,
            c1: req("C1")?,
            c2: req("C2")?,
            correction: None,
        };
        let c3 = get("C3").unwrap_or(0.0);
        let c4 = get("C4").unwrap_or(0.0);
        match model_type {
            1 => {
                if c3 != 0.0 || c4 != 0.0 {
                    return Err(unsupported(format!("m/z calibration model 1 with C3 = {c3}, C4 = {c4} is not supported")));
                }
            }
            2 => {
                if c3 != cal.c0 || c4 != cal.c2 {
                    return Err(unsupported(
                        "m/z calibration model 2 with C3/C4 differing from C0/C2 is not supported".to_string(),
                    ));
                }
                let n = req("C7")?;
                if n < 0.0 || n.fract() != 0.0 {
                    return Err(unsupported(format!("m/z calibration model 2 with C7 = {n}")));
                }
                let coefficients = (0..n as usize)
                    .map(|k| req(&format!("C{}", 8 + k)))
                    .collect::<io::Result<Vec<f64>>>()?;
                cal.correction = Some(MzCorrection { low: req("C5")?, high: req("C6")?, coefficients });
            }
            m => return Err(unsupported(format!("m/z calibration model {m} is not supported"))),
        }
        Ok(cal)
    }

    /// The conversion for a frame with temperatures `t1` and `t2`.
    pub fn for_frame(&self, t1: f64, t2: f64) -> FrameMzConverter<'_> {
        let factor = temperature_factor((self.t1, self.t2), (t1, t2), (self.dc1, self.dc2));
        FrameMzConverter { cal: self, tof: TofQuadratic::new(self.c0, self.c1, self.c2, factor) }
    }
}

/// [`MzCalibration`] with the frame's temperature compensation applied.
#[derive(Debug, Clone, Copy)]
pub struct FrameMzConverter<'a> {
    cal: &'a MzCalibration,
    tof: TofQuadratic,
}

impl FrameMzConverter<'_> {
    /// m/z of a (fractional) sample index.
    pub fn index_to_mz(&self, index: f64) -> f64 {
        let c = self.cal;
        let mz = self.tof.mz(index * c.digitizer_timebase + c.digitizer_delay);
        match &c.correction {
            Some(corr) => corr.apply(mz),
            None => mz,
        }
    }
}

#[cfg(test)]
mod test {
    use super::*;

    fn from(cols: &[(&str, f64)]) -> io::Result<MzCalibration> {
        MzCalibration::from_columns(|n| cols.iter().find(|c| c.0 == n).map(|c| c.1))
    }

    /// `MzCalibration` of ProteoWizard's TSF test file
    /// 20percLaser_100fold_1_0_H6_MS.d (model 1).
    const MODEL1: &[(&str, f64)] = &[
        ("Id", 1.0),
        ("ModelType", 1.0),
        ("DigitizerTimebase", 0.2),
        ("DigitizerDelay", 31671.2),
        ("T1", 25.47668629423784),
        ("T2", 23.742058730421604),
        ("dC1", 20.0),
        ("dC2", 0.0),
        ("C0", 316.2938165280696),
        ("C1", 152568.38900505568),
        ("C2", -0.0026651031884957353),
        ("C3", 0.0),
        ("C4", 0.0),
    ];

    /// `MzCalibration` of ProteoWizard's TSF test file
    /// timsTOF_autoMSMS_Urine_50s_neg.d (model 2).
    const MODEL2: &[(&str, f64)] = &[
        ("Id", 1.0),
        ("ModelType", 2.0),
        ("DigitizerTimebase", 0.2),
        ("DigitizerDelay", 11713.6),
        ("T1", 26.033650228332323),
        ("T2", 31.759732732508898),
        ("dC1", 20.0),
        ("dC2", 0.0),
        ("C0", 321.6281669619091),
        ("C1", 154106.10635395756),
        ("C2", 0.0010977838105375988),
        ("C3", 321.6281669619091),
        ("C4", 0.0010977838105375988),
        ("C5", 111.985626),
        ("C6", 929.834709),
        ("C7", 7.0),
        ("C8", -0.008000452158366601),
        ("C9", 0.00011161355141355055),
        ("C10", -5.29643113538779e-07),
        ("C11", 1.2037715403038465e-09),
        ("C12", -1.4397727161577292e-12),
        ("C13", 8.502506375101492e-16),
        ("C14", -1.8370479745732004e-19),
    ];

    /// (sample index, m/z reported by ProteoWizard with Bruker's TIMS SDK)
    /// for line peaks of frame 1; compared at 32 bit float precision.
    fn check(cal: &MzCalibration, t1: f64, t2: f64, cases: &[(f64, f64)]) {
        let conv = cal.for_frame(t1, t2);
        for (index, expected) in cases {
            let mz = conv.index_to_mz(*index);
            assert_eq!(mz as f32, *expected as f32, "index {index}: {mz} vs {expected}");
            assert!(((mz - expected) / expected).abs() < 1e-12);
        }
    }

    #[test]
    fn test_model1_vs_bruker() {
        let cal = from(MODEL1).unwrap();
        check(
            &cal,
            25.527562864027747,
            23.953219852773348,
            &[(62740.17479674797, 294.0809247643724), (86465.39676290464, 361.086309858393), (360764.152173913, 1634.7310120513491)],
        );
    }

    #[test]
    fn test_model2_vs_bruker() {
        let cal = from(MODEL2).unwrap();
        check(
            &cal,
            26.048285014622895,
            31.906942058709145,
            &[
                // below the correction range, far and within the fade
                (221.5, 20.155193851563446),
                (77259.97916666667, 111.04787914506481),
                // inside the range
                (227807.9090909091, 499.86573762004514),
                // above the range, within the fade and far
                (331518.59375, 930.2539893330588),
                (402238.20588235295, 1299.7694221860754),
            ],
        );
    }

    #[test]
    fn test_rejects_unvalidated_layouts() {
        let mut m3 = MODEL1.to_vec();
        m3[1] = ("ModelType", 3.0);
        assert!(from(&m3).is_err());
        let mut m1 = MODEL1.to_vec();
        m1[11] = ("C3", 1.0);
        assert!(from(&m1).is_err());
        let mut m2 = MODEL2.to_vec();
        m2[11] = ("C3", 1.0);
        assert!(from(&m2).is_err());
    }
}
