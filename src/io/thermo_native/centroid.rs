//! Centroiding of profile scans, reproducing the peak list that Thermo's
//! RawFileReader computes for a profile scan (its "ToCentroid" conversion).
//!
//! Each segment of the profile is walked once. A peak starts at the first
//! point with intensity of at least 1 and grows until a point falls below 1,
//! the peak shape suggests two overlapping peaks, or the peak becomes wider
//! than twice the run's mass tolerance. A peak's intensity is the sum of its
//! points; its mass is derived from the running sums and the grid spacing.
//! Segments are then merged in order of their low mass, and peaks closer
//! than the tolerance are combined (intensity weighted mass, summed
//! intensity).
use std::fmt;

/// The mass tolerance unit stored in the run header.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum ToleranceUnit {
    Mmu,
    Ppm,
    Amu,
    None,
}

impl ToleranceUnit {
    /// From the run header's tolerance unit code.
    pub fn from_code(code: i32) -> Self {
        match code {
            0 => Self::Mmu,
            1 => Self::Ppm,
            2 => Self::Amu,
            _ => Self::None,
        }
    }
}

/// Tolerance settings of a run (from its run header).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct CentroidParameters {
    pub unit: ToleranceUnit,
    /// The run header's mass resolution, in `unit`
    pub resolution: f64,
}

impl CentroidParameters {
    /// The tolerance in m/z at mass `mz`. For ppm the product is formed as
    /// $mz \cdot 10^{-6} \cdot w$ in that order.
    fn tolerance_at(&self, mz: f64) -> f64 {
        match self.unit {
            ToleranceUnit::Ppm => mz * 1e-6 * self.resolution,
            ToleranceUnit::Mmu => 0.001 * self.resolution,
            ToleranceUnit::Amu | ToleranceUnit::None => self.resolution,
        }
    }
}

#[derive(Debug, Clone, PartialEq)]
pub enum CentroidError {
    /// A segment has fewer than two points, or no usable grid spacing.
    DegenerateSegment(usize),
    /// Segment lengths do not add up to the number of points.
    SegmentMismatch,
    /// The scan has no segments.
    NoSegments,
    /// With a ppm tolerance, merging ran past the previous segment's peaks.
    PpmMergeOverrun,
}

impl fmt::Display for CentroidError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::DegenerateSegment(i) => write!(f, "segment {i} cannot be centroided"),
            Self::SegmentMismatch => write!(f, "segment lengths do not match the points"),
            Self::NoSegments => write!(f, "scan has no segments"),
            Self::PpmMergeOverrun => write!(f, "ppm merge ran past the previous segment"),
        }
    }
}

impl std::error::Error for CentroidError {}

/// Whether a 32 bit packet type denotes profile data that the conversion
/// applies to.
pub fn is_profile_packet_type(packet_type: u32) -> bool {
    match packet_type >> 16 {
        0 => matches!(packet_type & 0xffff, 0 | 3 | 7 | 8 | 9 | 10 | 11 | 14 | 16 | 19 | 21 | 22 | 23),
        2 => true,
        _ => false,
    }
}

#[derive(Debug, Clone, Copy)]
struct Peak {
    mz: f64,
    intensity: f64,
}

impl Peak {
    /// Fold `other` into this peak.
    fn absorb(&mut self, other: &Peak) {
        self.mz = (self.mz * self.intensity + other.mz * other.intensity) / (self.intensity + other.intensity);
        self.intensity += other.intensity;
    }
}

/// $\lceil x \rceil$ after rounding $x$ to 15 significant decimal digits,
/// so that e.g. $0.5 / 0.1 = 5.000000000000001$ gives 5.
fn ceil_15_digits(x: f64) -> f64 {
    if !x.is_finite() || x == 0.0 {
        return x.ceil();
    }
    let rounded: f64 = format!("{x:.14e}").parse().unwrap_or(x);
    rounded.ceil()
}

/// Peaks of one segment occupying `mz[start..start + len]`.
fn segment_peaks(
    mz: &[f64],
    intensity: &[f64],
    start: usize,
    len: usize,
    params: &CentroidParameters,
    segment: usize,
) -> Result<Vec<Peak>, CentroidError> {
    if len < 2 {
        return Err(CentroidError::DegenerateSegment(segment));
    }
    let total = mz.len();
    let mut spacing = mz[start + 1] - mz[start];
    if spacing < 1e-30 {
        if start + 2 >= total {
            return Err(CentroidError::DegenerateSegment(segment));
        }
        spacing = mz[start + 2] - mz[start + 1];
        if spacing < 1e-30 {
            return Err(CentroidError::DegenerateSegment(segment));
        }
    }
    let width = ceil_15_digits(params.tolerance_at(mz[start]) / spacing);
    let max_points = 2 * (width as i64);
    let end = start + len - 2;
    let y = intensity;
    let mut peaks = Vec::new();
    let mut i = start;
    while i < end {
        // skip points below 1; the test position is consumed even when the
        // skip stops at the end
        while y[i] < 1.0 {
            let more = i < end;
            i += 1;
            if !more {
                break;
            }
        }
        let (mut sum, mut weight, mut taken) = (0.0f64, 0.0f64, 0i64);
        let (mut stop, mut split) = (false, false);
        while i < end {
            if stop {
                break;
            }
            if y[i] >= 1.0 {
                sum += y[i];
                weight += sum;
                taken += 1;
            } else {
                stop = true;
            }
            if taken > 3 {
                split |= y[i - 2] >= y[i + 1] && y[i - 1] < y[i + 2] && taken >= 3;
                stop |= split;
                split |= y[i - 1] * 2.0 < y[i - 2];
                stop |= split;
                split |= y[i + 1] * 2.0 < y[i + 2];
                stop |= split;
            }
            stop = stop || taken > max_points;
            i += 1;
        }
        if split && i < end && y[i] > 1.0 {
            sum += y[i];
            weight += sum;
            i += 1;
        }
        if sum > 0.0 {
            let offset = (weight / sum + 1.0) * spacing;
            peaks.push(Peak { mz: mz[i] - offset, intensity: sum });
        }
    }
    Ok(peaks)
}

/// Centroid a profile scan.
///
/// `segment_lengths` gives the number of points of each segment in order;
/// `segment_lows` the low mass of each segment's range, used to order the
/// segments (when empty, the given order is kept). Returns (m/z, intensity).
pub fn centroid_profile(
    mz: &[f64],
    intensity: &[f64],
    segment_lengths: &[usize],
    segment_lows: &[f64],
    params: &CentroidParameters,
) -> Result<(Vec<f64>, Vec<f64>), CentroidError> {
    if segment_lengths.is_empty() {
        return Err(CentroidError::NoSegments);
    }
    if segment_lengths.iter().sum::<usize>() != mz.len() || intensity.len() != mz.len() {
        return Err(CentroidError::SegmentMismatch);
    }
    let mut lists = Vec::with_capacity(segment_lengths.len());
    let mut start = 0;
    for (k, len) in segment_lengths.iter().enumerate() {
        lists.push(segment_peaks(mz, intensity, start, *len, params, k)?);
        start += len;
    }
    // stable ordering by the segments' low mass
    let mut order: Vec<usize> = (0..lists.len()).collect();
    if segment_lows.len() == lists.len() {
        order.sort_by(|a, b| segment_lows[*a].partial_cmp(&segment_lows[*b]).unwrap_or(std::cmp::Ordering::Equal));
    }

    let mut previous: Option<Vec<Peak>> = None;
    for k in order {
        let current = &lists[k];
        let mut merged: Vec<Peak> = Vec::new();
        let (mut j, mut c) = (0usize, 0usize);
        let prev_len = previous.as_ref().map(|p| p.len()).unwrap_or(0);
        while j < prev_len || c < current.len() {
            let tolerance = match (params.unit, &previous) {
                (ToleranceUnit::Ppm, Some(p)) => {
                    let m = p.get(j).ok_or(CentroidError::PpmMergeOverrun)?.mz;
                    m * 1e-6 * params.resolution
                }
                (ToleranceUnit::Ppm, None) => 1e-6 * params.resolution,
                (ToleranceUnit::Mmu, _) => 0.001 * params.resolution,
                _ => params.resolution,
            };
            let peak = match &previous {
                Some(p) if j < prev_len => {
                    if c < current.len() {
                        let delta = p[j].mz - current[c].mz;
                        if delta < -tolerance {
                            j += 1;
                            p[j - 1]
                        } else if delta > tolerance {
                            c += 1;
                            current[c - 1]
                        } else {
                            let mut both = p[j];
                            both.absorb(&current[c]);
                            j += 1;
                            c += 1;
                            both
                        }
                    } else {
                        j += 1;
                        p[j - 1]
                    }
                }
                _ => {
                    c += 1;
                    current[c - 1]
                }
            };
            if peak.intensity > 0.0 {
                match merged.last_mut() {
                    Some(last) if peak.mz - last.mz < tolerance => last.absorb(&peak),
                    _ => merged.push(peak),
                }
            }
        }
        previous = Some(merged);
    }
    let peaks = previous.unwrap_or_default();
    Ok((peaks.iter().map(|p| p.mz).collect(), peaks.iter().map(|p| p.intensity).collect()))
}

#[cfg(test)]
mod test {
    use super::*;

    #[test]
    fn test_ceil_15_digits() {
        assert_eq!(ceil_15_digits(0.5 / 0.1), 5.0);
        assert_eq!(ceil_15_digits(5.01), 6.0);
        assert_eq!(ceil_15_digits(4.0), 4.0);
    }

    #[test]
    fn test_profile_types() {
        assert!(is_profile_packet_type(21));
        assert!(is_profile_packet_type(19));
        assert!(!is_profile_packet_type(20));
        assert!(!is_profile_packet_type((1 << 16) | 21));
        assert!(is_profile_packet_type(2 << 16));
    }

    #[test]
    fn test_single_peak() {
        let params = CentroidParameters { unit: ToleranceUnit::Amu, resolution: 0.5 };
        let mz: Vec<f64> = (0..10).map(|k| 100.0 + 0.1 * k as f64).collect();
        let intensity = vec![0.0, 0.0, 10.0, 20.0, 10.0, 0.0, 0.0, 0.0, 0.0, 0.0];
        let (m, i) = centroid_profile(&mz, &intensity, &[10], &[], &params).unwrap();
        assert_eq!(i, vec![40.0]);
        assert_eq!(m.len(), 1);
        // the point ending the peak (index 5) is consumed, so the mass is
        // taken back from index 6: W / S = (10 + 30 + 40) / 40 = 2
        assert!((m[0] - (mz[6] - 3.0 * (mz[1] - mz[0]))).abs() < 1e-12);
    }
}
