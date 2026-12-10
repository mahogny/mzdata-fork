//! Decoding of mass spectrum data packets.
//!
//! Currently implements the "advanced" packet family used by linear trap and
//! Orbitrap/FT instruments (packet layouts 18-21). The output mirrors the
//! "segmented scan" view: profile points (with zero padding) for profile
//! packets and centroids for centroid packets, all segments concatenated.

use std::io;

use super::bytes::{rd_f32, rd_f64, rd_i32, rd_u32, ByteSource};

pub const LINEAR_TRAP_CENTROID: u32 = 18;
pub const LINEAR_TRAP_PROFILE: u32 = 19;
pub const FT_CENTROID: u32 = 20;
pub const FT_PROFILE: u32 = 21;

const PACKET_HEADER_SIZE: usize = 32;
const PROFILE_SEGMENT_SIZE: usize = 24;
const NOISE_INFO_SIZE: usize = 12;

#[derive(Debug, Clone, Copy, Default)]
pub struct PacketHeader {
    pub num_segments: u32,
    pub num_profile_words: u32,
    pub num_centroid_words: u32,
    pub default_feature_word: u32,
    pub num_non_default_feature_words: u32,
    pub num_expansion_words: u32,
    pub num_noise_info_words: u32,
    pub num_debug_info_words: u32,
}

impl PacketHeader {
    fn parse(b: &[u8]) -> Self {
        Self {
            num_segments: rd_u32(b, 0),
            num_profile_words: rd_u32(b, 4),
            num_centroid_words: rd_u32(b, 8),
            default_feature_word: rd_u32(b, 12),
            num_non_default_feature_words: rd_u32(b, 16),
            num_expansion_words: rd_u32(b, 20),
            num_noise_info_words: rd_u32(b, 24),
            num_debug_info_words: rd_u32(b, 28),
        }
    }

    /// Total packet size in bytes, including the header.
    pub fn packet_size(&self) -> usize {
        let words = self.num_profile_words as usize
            + self.num_centroid_words as usize
            + self.num_non_default_feature_words as usize
            + self.num_expansion_words as usize
            + self.num_noise_info_words as usize
            + self.num_debug_info_words as usize;
        PACKET_HEADER_SIZE + 8 * self.num_segments as usize + 4 * words
    }
}

/// A centroid ("label") peak.
#[derive(Debug, Clone, Copy, Default, PartialEq)]
pub struct LabelPeak {
    pub mass: f64,
    pub intensity: f64,
    pub resolution: f32,
    pub charge: u8,
    pub flags: u8,
    /// Noise level at this mass, interpolated from the packet's noise table.
    pub noise: f32,
    /// Baseline level at this mass, interpolated from the packet's noise table.
    pub baseline: f32,
}

#[derive(Debug, Clone, Copy, Default, PartialEq)]
pub struct NoiseInfo {
    pub mass: f32,
    pub noise: f32,
    pub baseline: f32,
}

/// Decoded profile or centroid points.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct Points {
    pub mz: Vec<f64>,
    pub intensity: Vec<f64>,
    /// Number of points in each segment.
    pub segment_lengths: Vec<usize>,
}

impl Points {
    fn push(&mut self, mz: f64, intensity: f64) {
        self.mz.push(mz);
        self.intensity.push(intensity);
    }
    fn pop(&mut self) {
        self.mz.pop();
        self.intensity.pop();
    }
    fn truncate(&mut self, n: usize) {
        self.mz.truncate(n);
        self.intensity.truncate(n);
    }
    pub fn len(&self) -> usize {
        self.mz.len()
    }
    pub fn is_empty(&self) -> bool {
        self.mz.is_empty()
    }
}

/// A parsed advanced (linear trap / FT) packet.
#[derive(Debug, Clone, Default)]
pub struct AdvancedPacket {
    pub header: PacketHeader,
    pub segment_ranges: Vec<(f32, f32)>,
    profile: Vec<u8>,
    centroids: Vec<u8>,
    pub non_default_features: Vec<u32>,
    pub widths: Option<Vec<f32>>,
    pub noise: Vec<NoiseInfo>,
    pub debug: Vec<u8>,
}

impl AdvancedPacket {
    pub fn read(src: &dyn ByteSource, offset: u64) -> io::Result<Self> {
        let mut hb = [0u8; PACKET_HEADER_SIZE];
        src.read_at(offset, &mut hb)?;
        let header = PacketHeader::parse(&hb);
        let mut buf = vec![0u8; header.packet_size()];
        src.read_at(offset, &mut buf)?;
        Ok(Self::parse(&buf))
    }

    pub fn parse(b: &[u8]) -> Self {
        let header = PacketHeader::parse(b);
        let mut p = PACKET_HEADER_SIZE;
        let segment_ranges = (0..header.num_segments as usize)
            .map(|i| (rd_f32(b, p + 8 * i), rd_f32(b, p + 8 * i + 4)))
            .collect();
        p += 8 * header.num_segments as usize;
        let n = header.num_profile_words as usize * 4;
        let profile = b[p..p + n].to_vec();
        p += n;
        let n = header.num_centroid_words as usize * 4;
        let centroids = b[p..p + n].to_vec();
        p += n;
        let non_default_features = (0..header.num_non_default_feature_words as usize)
            .map(|i| rd_u32(b, p + 4 * i))
            .collect();
        p += header.num_non_default_feature_words as usize * 4;
        let mut widths = None;
        if header.num_expansion_words != 0 {
            let has = rd_i32(b, p) > 0;
            let nw = header.num_expansion_words as usize - 1;
            p += 4;
            if has {
                widths = Some((0..nw).map(|i| rd_f32(b, p + 4 * i)).collect());
                p += nw * 4;
            }
            // Note: when the has-widths flag is not set, only the flag word is
            // consumed, matching the reference implementation.
        }
        let mut noise = Vec::new();
        if header.num_noise_info_words != 0 {
            let total = header.num_noise_info_words as usize * 4;
            noise = (0..total / NOISE_INFO_SIZE)
                .map(|i| {
                    let o = p + i * NOISE_INFO_SIZE;
                    NoiseInfo {
                        mass: rd_f32(b, o),
                        noise: rd_f32(b, o + 4),
                        baseline: rd_f32(b, o + 8),
                    }
                })
                .collect();
            p += total;
        }
        let n = header.num_debug_info_words as usize * 4;
        let debug = b[p..p + n].to_vec();
        Self {
            header,
            segment_ranges,
            profile,
            centroids,
            non_default_features,
            widths,
            noise,
            debug,
        }
    }

    /// Centroids are stored as (f64 mass, f32 intensity) instead of
    /// (f32, f32).
    pub fn has_accurate_mass_centroids(&self) -> bool {
        let w = self.header.default_feature_word;
        (w & 0x40) == 0 && (w & 0x10000) != 0
    }

    /// FT profile sub-segments carry an extra f32 mass offset.
    pub fn uses_ft_profile_subsegment(&self) -> bool {
        let w = self.header.default_feature_word;
        (w & 0x40) == 0 && (w & 0x80) != 0
    }

    /// Whether per-peak charge and flag annotations are expanded.
    fn expansion_switches(&self) -> (bool, [bool; 6]) {
        // [charge, reference, merged, fragmented, exception, modified]
        let w = self.header.default_feature_word;
        let mut sw = [true; 6];
        if (w & 0x20000) == 0 {
            let empty = self.header.num_profile_words == 0
                && self.widths.is_none()
                && w == 0
                && self.header.num_non_default_feature_words == 0;
            return (!empty, sw);
        }
        if self.header.num_profile_words == 0 && self.widths.is_none() && (w & 0x3FFFF) == 0x3FFFF {
            return (false, sw);
        }
        for (i, bit) in [1u32, 2, 4, 8, 0x10, 0x20].iter().enumerate() {
            if (w & bit) != 0 {
                sw[i] = false;
            }
        }
        (true, sw)
    }

    fn feature_flags(&self, feature: u32, sw: &[bool; 6]) -> (u8, bool) {
        let mut flags = 0u8;
        let mut is_ref = false;
        if sw[5] && (feature & 0x80000) != 0 {
            flags |= if (self.header.default_feature_word & 0x100) != 0 { 32 } else { 16 };
        }
        if sw[4] && (feature & 0x100000) != 0 {
            flags |= 8;
            is_ref = true;
        }
        if sw[1] && (feature & 0x200000) != 0 {
            flags |= 4;
            is_ref = true;
        }
        if sw[2] && (feature & 0x400000) != 0 {
            flags |= 2;
        }
        if sw[3] && (feature & 0x800000) != 0 {
            flags |= 1;
        }
        (flags, is_ref)
    }

    /// The centroid ("label") peaks of the packet, including reference and
    /// exception peaks, with charge states and flags applied.
    pub fn label_peaks(&self) -> Vec<LabelPeak> {
        if self.header.num_centroid_words == 0 {
            return Vec::new();
        }
        let (go, sw) = self.expansion_switches();
        let accurate = self.has_accurate_mass_centroids();
        let stride = if accurate { 12 } else { 8 };
        let w = self.header.default_feature_word;
        let mut default_charge = 0u8;
        let mut default_flags = 0u8;
        if go {
            if sw[0] {
                default_charge = ((w & 0xFF000000) >> 24) as u8;
            }
            if (w & 0xF80000) != 0 {
                default_flags = self.feature_flags(w, &sw).0;
            }
        }
        let b = &self.centroids;
        let mut peaks = Vec::new();
        let mut p = 0usize;
        let mut ri = 0usize;
        for _ in 0..self.header.num_segments {
            let n = rd_u32(b, p) as usize;
            p += 4;
            for _ in 0..n {
                let (mass, intensity) = if accurate {
                    (rd_f64(b, p), rd_f32(b, p + 8) as f64)
                } else {
                    (rd_f32(b, p) as f64, rd_f32(b, p + 4) as f64)
                };
                let resolution = match &self.widths {
                    Some(ws) => {
                        let r = ws.get(ri).copied().unwrap_or(0.0);
                        ri += 1;
                        r
                    }
                    None => 0.0,
                };
                peaks.push(LabelPeak {
                    mass,
                    intensity,
                    resolution,
                    charge: default_charge,
                    flags: default_flags,
                    noise: 0.0,
                    baseline: 0.0,
                });
                p += stride;
            }
        }
        if go {
            let expand_charge = sw[0];
            let n = peaks.len();
            for &f in &self.non_default_features {
                let i = (f & 0x3FFFF) as usize;
                if i >= n {
                    continue;
                }
                if expand_charge {
                    peaks[i].charge = ((f & 0xFF000000) >> 24) as u8;
                }
                if (f & 0xF80000) != 0 {
                    peaks[i].flags |= self.feature_flags(f, &sw).0;
                }
            }
        }
        apply_noise(&mut peaks, &self.noise);
        peaks
    }

    /// Centroid points, all segments concatenated, reference peaks included.
    pub fn centroid_points(&self) -> Points {
        let mut out = Points::default();
        if self.header.num_centroid_words == 0 {
            return out;
        }
        let accurate = self.has_accurate_mass_centroids();
        let stride = if accurate { 12 } else { 8 };
        let b = &self.centroids;
        let mut p = 0usize;
        for _ in 0..self.header.num_segments {
            let n = rd_u32(b, p) as usize;
            p += 4;
            for _ in 0..n {
                if accurate {
                    out.push(rd_f64(b, p), rd_f32(b, p + 8) as f64);
                } else {
                    out.push(rd_f32(b, p) as f64, rd_f32(b, p + 4) as f64);
                }
                p += stride;
            }
            out.segment_lengths.push(n);
        }
        out
    }

    /// Linear trap profile expansion (equally spaced m/z grid).
    pub fn linear_trap_profile(&self, zero_padding: bool) -> Points {
        let mut out = Points::default();
        if self.header.num_profile_words == 0 {
            return out;
        }
        let b = &self.profile;
        let mut p = 0usize;
        for _ in 0..self.header.num_segments {
            let seg_start = out.len();
            let base = rd_f64(b, p);
            let spacing = rd_f64(b, p + 8);
            let nsub = rd_i32(b, p + 16);
            let nexp = rd_i32(b, p + 20);
            p += PROFILE_SEGMENT_SIZE;
            let mut j: i32 = 1;
            for _ in 0..nsub {
                let start = rd_i32(b, p) + 1;
                let count = rd_i32(b, p + 4);
                p += 8;
                if start > j {
                    if zero_padding {
                        while j < start {
                            out.push(base + j as f64 * spacing, 0.0);
                            j += 1;
                        }
                    } else {
                        j = start;
                    }
                } else if start < j {
                    let k = (j - start) as usize;
                    let n = out.len();
                    out.truncate(n.saturating_sub(k));
                    j = start;
                }
                let triples = count / 3 * 3;
                let mut l = 0;
                while l < triples {
                    let mut m = base + j as f64 * spacing;
                    out.push(m, rd_f32(b, p) as f64);
                    m += spacing;
                    out.push(m, rd_f32(b, p + 4) as f64);
                    out.push(m + spacing, rd_f32(b, p + 8) as f64);
                    p += 12;
                    j += 3;
                    l += 3;
                }
                while l < count {
                    out.push(base + j as f64 * spacing, rd_f32(b, p) as f64);
                    p += 4;
                    j += 1;
                    l += 1;
                }
            }
            if zero_padding && nsub > 0 {
                while j < nexp {
                    out.push(base + j as f64 * spacing, 0.0);
                    j += 1;
                }
            }
            out.segment_lengths.push(out.len() - seg_start);
        }
        out
    }

    /// FT (Orbitrap) profile expansion. Points are stored on a frequency
    /// grid and converted to m/z with the scan event's mass calibrators.
    pub fn ft_profile(&self, calibrators: &[f64]) -> io::Result<Points> {
        let mut out = Points::default();
        if self.header.num_profile_words == 0 {
            return Ok(out);
        }
        if calibrators.len() < 4 {
            return Err(io::Error::new(io::ErrorKind::InvalidData, "not enough mass calibration coefficients"));
        }
        let c1 = calibrators[2];
        let c2 = calibrators[3];
        let c3 = if calibrators.len() >= 5 { calibrators[4] } else { 0.0 };
        let cal = Calibration { c1, c2, c3, use_c3: c3 != 0.0 };
        let ft_sub = self.uses_ft_profile_subsegment();
        let b = &self.profile;
        let mut p = 0usize;
        let mut min_mass = -1.0f64;
        for _ in 0..self.header.num_segments {
            let seg_start = out.len();
            let base = rd_f64(b, p);
            let spacing = rd_f64(b, p + 8);
            let nsub = rd_u32(b, p + 16);
            let nexp = rd_u32(b, p + 20) as i64;
            p += PROFILE_SEGMENT_SIZE;
            let grid = Grid { base, spacing, cal };

            // ProcessSubsegments
            let mut num: i64 = 1;
            let mut off = 0f32;
            for _ in 0..nsub {
                let start = rd_u32(b, p) as i64;
                let count = rd_u32(b, p + 4) as i64;
                p += 8;
                if ft_sub {
                    off = rd_f32(b, p);
                    p += 4;
                }
                if count == 0 {
                    continue;
                }
                if start < num {
                    if !out.is_empty() {
                        out.pop();
                        num = start;
                    }
                } else {
                    num = grid.add_zero_packets(&mut out, num, start, off, &mut min_mass, false);
                }
                let end = num + count;
                let mut k = 0usize;
                let val = |k: usize| rd_f32(b, p + 4 * k) as f64;
                let mut freq = grid.freq(num);
                num += 1;
                let mut mass = grid.mass(off, freq);
                if mass <= min_mass {
                    let mut correcting = true;
                    min_mass += 1e-5;
                    out.push(min_mass, val(k));
                    k += 1;
                    while num < end && correcting {
                        freq = grid.freq(num);
                        num += 1;
                        mass = grid.mass(off, freq);
                        if mass <= min_mass {
                            min_mass += 1e-5;
                            mass = min_mass;
                        } else {
                            correcting = false;
                        }
                        out.push(mass, val(k));
                        k += 1;
                    }
                } else {
                    out.push(mass, val(k));
                    k += 1;
                }
                let stop3 = end - 2;
                while num < stop3 {
                    out.push(grid.mass(off, grid.freq(num)), val(k));
                    out.push(grid.mass(off, grid.freq(num + 1)), val(k + 1));
                    out.push(grid.mass(off, grid.freq(num + 2)), val(k + 2));
                    num += 3;
                    k += 3;
                }
                while num < end {
                    out.push(grid.mass(off, grid.freq(num)), val(k));
                    num += 1;
                    k += 1;
                }
                p += 4 * count as usize;
                min_mass = *out.mz.last().unwrap();
            }
            if num < nexp {
                grid.add_zero_packets(&mut out, num, nexp, off, &mut min_mass, true);
            }
            out.segment_lengths.push(out.len() - seg_start);
        }
        Ok(out)
    }
}

/// Assign noise and baseline to peaks (sorted by mass) by linear
/// interpolation between the noise table's nodes, holding the first and last
/// node's values constant outside the table.
fn apply_noise(peaks: &mut [LabelPeak], noise: &[NoiseInfo]) {
    let (Some(first), Some(last)) = (noise.first(), noise.last()) else {
        return;
    };
    let mut i = 0;
    while i < peaks.len() && peaks[i].mass <= first.mass as f64 {
        peaks[i].noise = first.noise;
        peaks[i].baseline = first.baseline;
        i += 1;
    }
    for w in noise.windows(2) {
        let (a, b) = (&w[0], &w[1]);
        let line = |va: f32, vb: f32| {
            let slope = (vb as f64 - va as f64) / (b.mass as f64 - a.mass as f64);
            (slope, va as f64 - slope * a.mass as f64)
        };
        let (sn, cn) = line(a.noise, b.noise);
        let (sb, cb) = line(a.baseline, b.baseline);
        while i < peaks.len() && peaks[i].mass <= b.mass as f64 {
            let m = peaks[i].mass;
            peaks[i].noise = (sn * m + cn) as f32;
            peaks[i].baseline = (sb * m + cb) as f32;
            i += 1;
        }
    }
    for p in peaks[i..].iter_mut() {
        p.noise = last.noise;
        p.baseline = last.baseline;
    }
}

#[derive(Clone, Copy)]
struct Calibration {
    c1: f64,
    c2: f64,
    c3: f64,
    use_c3: bool,
}

#[derive(Clone, Copy)]
struct Grid {
    base: f64,
    spacing: f64,
    cal: Calibration,
}

impl Grid {
    #[inline]
    fn freq(&self, i: i64) -> f64 {
        self.base + i as f64 * self.spacing
    }

    #[inline]
    fn mass(&self, off: f32, f: f64) -> f64 {
        let c = &self.cal;
        if c.use_c3 {
            let f2 = f * f;
            c.c1 / f + c.c2 / f2 + c.c3 / (f2 * f2) + off as f64
        } else {
            (c.c1 + c.c2 / f) / f + off as f64
        }
    }

    fn add_zeros_with_correction(
        &self,
        out: &mut Points,
        mut start: i64,
        off: f32,
        min_mass: &mut f64,
        freq: f64,
        end: i64,
    ) -> f64 {
        *min_mass += 1e-5;
        let mut m = *min_mass;
        let _ = freq;
        out.push(m, 0.0);
        while start < end {
            let f = self.freq(start);
            start += 1;
            m = self.mass(off, f);
            if m <= *min_mass {
                *min_mass += 1e-5;
                m = *min_mass;
            }
            out.push(m, 0.0);
        }
        m
    }

    fn add_zero_packets(
        &self,
        out: &mut Points,
        mut start: i64,
        end: i64,
        off: f32,
        min_mass: &mut f64,
        appending: bool,
    ) -> i64 {
        let n = end - start;
        let mut m = *min_mass;
        if n <= 8 {
            while start < end {
                let f = self.freq(start);
                start += 1;
                m = self.mass(off, f);
                if m <= *min_mass {
                    *min_mass += 1e-5;
                    m = *min_mass;
                }
                out.push(m, 0.0);
            }
        } else {
            let lim = start + 4;
            let f = self.freq(start);
            start += 1;
            m = self.mass(off, f);
            if m <= *min_mass {
                m = self.add_zeros_with_correction(out, start, off, min_mass, f, lim);
            } else {
                out.push(m, 0.0);
                while start < lim {
                    let f = self.freq(start);
                    start += 1;
                    m = self.mass(off, f);
                    out.push(m, 0.0);
                }
            }
            if appending {
                start = end - 4 + 1;
                while start <= end {
                    let f = self.freq(start);
                    start += 1;
                    m = self.mass(off, f);
                    if m <= *min_mass {
                        *min_mass += 1e-5;
                        m = *min_mass;
                    }
                    out.push(m, 0.0);
                }
                start = end + 1;
            } else {
                start = end - 4;
                let f = self.freq(start);
                start += 1;
                m = self.mass(off, f);
                if m <= *min_mass {
                    m = self.add_zeros_with_correction(out, start, off, min_mass, f, end);
                } else {
                    out.push(m, 0.0);
                    while start < end {
                        let f = self.freq(start);
                        start += 1;
                        m = self.mass(off, f);
                        out.push(m, 0.0);
                    }
                }
                start = end;
            }
        }
        *min_mass = m;
        start
    }
}
