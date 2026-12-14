//! Time-of-flight m/z calibration arithmetic shared by the Bruker BAF and
//! TSF readers.
//!
//! The flight time of an ion of m/z $m$ is
//!
//! $$ tof = c_0 + \sqrt{10^{12} / (c_1 f)} \sqrt{m} + \frac{c_2}{f} m,
//! \quad f = 1 + \frac{dC_1 (T_1 - t_1) + dC_2 (T_2 - t_2)}{10^6} $$
//!
//! where $T_1, T_2$ are the calibration's reference temperatures, $t_1, t_2$
//! those at acquisition and $dC_1, dC_2$ the temperature coefficients in ppm
//! per degree. A second stage ([`MzCorrection`]) may follow.

/// The temperature factor $f$.
pub fn temperature_factor(reference: (f64, f64), current: (f64, f64), coefficients: (f64, f64)) -> f64 {
    1.0 + (coefficients.0 * (reference.0 - current.0) + coefficients.1 * (reference.1 - current.1)) / 1.0e6
}

/// The first stage with the temperature factor applied: flight time to
/// m/z, before any [`MzCorrection`].
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct TofQuadratic {
    c0: f64,
    linear: f64,
    quadratic: f64,
}

impl TofQuadratic {
    pub fn new(c0: f64, c1: f64, c2: f64, factor: f64) -> Self {
        Self { c0, linear: (1.0e12 / (c1 * factor)).sqrt(), quadratic: c2 / factor }
    }

    pub fn mz(&self, tof: f64) -> f64 {
        let c = self.c0 - tof;
        // root of quadratic * s^2 + linear * s + c = 0, in the form that
        // stays accurate when the quadratic term is small
        let s = if self.quadratic == 0.0 {
            -c / self.linear
        } else {
            let d = (self.linear * self.linear - 4.0 * self.quadratic * c).sqrt();
            c / (-0.5 * (self.linear + d.copysign(self.linear)))
        };
        s * s
    }
}

/// A polynomial m/z correction, valid on `[low, high]`: inside the range
/// $m \leftarrow m - P(m)$; outside it the correction at the nearest edge
/// $e$ fades out as $P(e) \exp(-(m - e)^2)$ (m/z in Th).
#[derive(Debug, Clone, PartialEq)]
pub struct MzCorrection {
    pub low: f64,
    pub high: f64,
    /// Coefficients, constant term first.
    pub coefficients: Vec<f64>,
}

impl MzCorrection {
    fn polynomial(&self, mz: f64) -> f64 {
        self.coefficients.iter().rev().fold(0.0, |acc, c| acc * mz + c)
    }

    /// The correction to subtract at m/z `mz`.
    pub fn at(&self, mz: f64) -> f64 {
        if mz < self.low {
            let d = mz - self.low;
            self.polynomial(self.low) * (-(d * d)).exp()
        } else if mz > self.high {
            let d = mz - self.high;
            self.polynomial(self.high) * (-(d * d)).exp()
        } else {
            self.polynomial(mz)
        }
    }

    /// The corrected m/z.
    pub fn apply(&self, mz: f64) -> f64 {
        mz - self.at(mz)
    }
}
