//! Spectrum payload blocks in `MSProfile.bin` and `MSPeak.bin`.
//!
//! Both files start with a 68 byte header, then hold one contiguous block
//! per spectrum descriptor. The block encodings, told apart by the file and
//! by the ratio of `ByteCount` to `PointCount`:
//!
//! | file | bytes | encoding | x |
//! |---|---|---|---|
//! | profile | $8 + 4n$ | `f32` start, `f32` step, $n$ `i32` intensities | m/z (quadrupole) |
//! | profile | other | LZF or run-length compressed `f64` start, `f64` step, $n$ `i32` | flight time |
//! | peak | $8n$ | $n$ `f32` m/z, then $n$ `i32` intensities | m/z (quadrupole) |
//! | peak | $12n$, TOF | $n$ `f64` flight times, then $n$ `f32` intensities | flight time |
//! | peak | $12n$, quadrupole | $n$ (`f64` m/z, `f32` intensity) | m/z |
//!
//! The quadrupole profile step is stored rounded to `f32`; Agilent's reader
//! reports points at multiples of the step rounded to 0.001 (checked on
//! all quadrupole profile scans of ProteoWizard's test data).
use std::io;

fn invalid(msg: impl Into<String>) -> io::Error {
    io::Error::new(io::ErrorKind::InvalidData, msg.into())
}

/// Decoded points before calibration
#[derive(Debug, Clone, Default)]
pub struct Points {
    pub x: Vec<f64>,
    pub intensity: Vec<f32>,
    /// `x` holds flight times that still need a mass calibration
    pub tof: bool,
}

/// Indices of the points kept from a profile: non-zero points and the zero
/// points next to them (as Agilent's reader reports quadrupole profiles).
fn kept(intensity: &[i64]) -> Vec<usize> {
    let n = intensity.len();
    (0..n)
        .filter(|&k| {
            intensity[k] != 0
                || (k > 0 && intensity[k - 1] != 0)
                || (k + 1 < n && intensity[k + 1] != 0)
        })
        .collect()
}

fn le_f32(b: &[u8], i: usize) -> f32 {
    f32::from_le_bytes(b[4 * i..4 * i + 4].try_into().unwrap())
}

fn le_i32(b: &[u8], i: usize) -> i32 {
    i32::from_le_bytes(b[4 * i..4 * i + 4].try_into().unwrap())
}

fn le_f64(b: &[u8], i: usize) -> f64 {
    f64::from_le_bytes(b[8 * i..8 * i + 8].try_into().unwrap())
}

/// A profile block, with zero runs reduced to their end points.
pub fn profile(block: &[u8], n: usize) -> io::Result<Points> {
    if block.len() == 8 + 4 * n {
        let x0 = le_f32(block, 0) as f64;
        let dx = le_f32(block, 1) as f64;
        let step = (dx * 1000.0).round() / 1000.0;
        let ints: Vec<i64> = (0..n).map(|k| le_i32(&block[8..], k) as i64).collect();
        let keep = kept(&ints);
        return Ok(Points {
            x: keep.iter().map(|&k| x0 + k as f64 * step).collect(),
            intensity: keep.iter().map(|&k| ints[k] as f32).collect(),
            tof: false,
        });
    }
    let (x0, dx, ints) = tof_profile(block, n)?;
    let keep = kept(&ints);
    Ok(Points {
        x: keep.iter().map(|&k| x0 + k as f64 * dx).collect(),
        intensity: keep.iter().map(|&k| ints[k] as f32).collect(),
        tof: true,
    })
}

const RLE_MARKER: [u8; 4] = [0x00, 0xff, 0x02, 0x90];

/// A compressed TOF profile block: (start, step, intensities).
fn tof_profile(block: &[u8], n: usize) -> io::Result<(f64, f64, Vec<i64>)> {
    // the run-length marker: 00 ff 02 90 in the files studied, or (IM-QTOF
    // drift bin spectra) the point count in 24 bits, then 90
    let marker = block.len() >= 24
        && (block[16..20] == RLE_MARKER
            || (block[19] == 0x90 && u32::from_le_bytes([block[16], block[17], block[18], 0]) as usize == n));
    if marker {
        let x0 = le_f64(block, 0);
        let dx = le_f64(block, 1);
        if x0.is_finite() && dx.is_finite() && x0 > 0.0 && dx > 0.0 {
            return Ok((x0, dx, run_length(&block[20..], n)?));
        }
    }
    let raw = lzf(block, 16 + 4 * n)?;
    if raw.len() != 16 + 4 * n {
        return Err(invalid(format!("profile block decompressed to {} bytes for {n} points", raw.len())));
    }
    let x0 = le_f64(&raw, 0);
    let dx = le_f64(&raw, 1);
    Ok((x0, dx, (0..n).map(|k| le_i32(&raw[16..], k) as i64).collect()))
}

/// The run-length encoding: an `i32` minus the first point's index, then
/// signed integers of a current width (initially 4 bytes). A value $v \ge 0$
/// is the current point's intensity; $v < 0$ with $u = -v - 1$ skips
/// $u \gg 2$ points and sets the width to $2^{u \& 3}$ bytes.
fn run_length(b: &[u8], n: usize) -> io::Result<Vec<i64>> {
    let mut out = vec![0i64; n];
    if b.len() < 4 {
        return Err(invalid("run-length profile block too short"));
    }
    let first = -(i32::from_le_bytes(b[0..4].try_into().unwrap()) as i64);
    if first < 0 {
        return Err(invalid("run-length profile block starts before its first point"));
    }
    let mut k = first as usize;
    let mut width = 4usize;
    let mut i = 4;
    while i + width <= b.len() {
        let v = match width {
            1 => b[i] as i8 as i64,
            2 => i16::from_le_bytes(b[i..i + 2].try_into().unwrap()) as i64,
            4 => i32::from_le_bytes(b[i..i + 4].try_into().unwrap()) as i64,
            _ => i64::from_le_bytes(b[i..i + 8].try_into().unwrap()),
        };
        i += width;
        if v >= 0 {
            if k >= n {
                return Err(invalid("run-length profile block runs past its point count"));
            }
            out[k] = v;
            k += 1;
        } else {
            let u = (-v - 1) as u64;
            k += (u >> 2) as usize;
            width = 1 << (u & 3);
        }
    }
    Ok(out)
}

/// Decompress a raw LZF stream (no frame header).
fn lzf(input: &[u8], expected: usize) -> io::Result<Vec<u8>> {
    let mut out = Vec::with_capacity(expected);
    let mut i = 0;
    let bad = || invalid("corrupt LZF profile block");
    while i < input.len() {
        let ctrl = input[i] as usize;
        i += 1;
        if ctrl < 32 {
            let len = ctrl + 1;
            let lit = input.get(i..i + len).ok_or_else(bad)?;
            out.extend_from_slice(lit);
            i += len;
        } else {
            let mut len = ctrl >> 5;
            if len == 7 {
                len += *input.get(i).ok_or_else(bad)? as usize;
                i += 1;
            }
            let back = ((ctrl & 0x1f) << 8) + *input.get(i).ok_or_else(bad)? as usize + 1;
            i += 1;
            if back > out.len() {
                return Err(bad());
            }
            let start = out.len() - back;
            for j in 0..len + 2 {
                let c = out[start + j];
                out.push(c);
            }
        }
    }
    Ok(out)
}

/// A peak (centroid) block. `tof` tells whether the instrument records
/// flight times (TOF and Q-TOF) rather than m/z (quadrupoles).
pub fn peaks(block: &[u8], n: usize, tof: bool) -> io::Result<Points> {
    if block.len() == 8 * n {
        return Ok(Points {
            x: (0..n).map(|k| le_f32(block, k) as f64).collect(),
            intensity: (0..n).map(|k| le_i32(&block[4 * n..], k) as f32).collect(),
            tof: false,
        });
    }
    if block.len() == 12 * n {
        if tof {
            return Ok(Points {
                x: (0..n).map(|k| le_f64(block, k)).collect(),
                intensity: (0..n).map(|k| le_f32(&block[8 * n..], k)).collect(),
                tof: true,
            });
        }
        return Ok(Points {
            x: (0..n).map(|k| le_f64(&block[12 * k..], 0)).collect(),
            intensity: (0..n).map(|k| le_f32(&block[12 * k + 8..], 0)).collect(),
            tof: false,
        });
    }
    // GC/MSD (MassHunter GC-MS): 64 bit m/z, then 64 bit abundances
    if block.len() == 16 * n && !tof {
        return Ok(Points {
            x: (0..n).map(|k| le_f64(block, k)).collect(),
            intensity: (0..n).map(|k| le_f64(&block[8 * n..], k) as f32).collect(),
            tof: false,
        });
    }
    Err(invalid(format!("peak block of {} bytes for {n} points", block.len())))
}

#[cfg(test)]
mod test {
    use super::*;

    #[test]
    fn test_lzf_axis_header() {
        // 16 bytes of an LZF block from an Agilent Q-TOF profile, quoted in
        // OpenARaw's format notes: x0 = 21338, dx = 0.5
        let b = [0x07, 0x00, 0x00, 0x00, 0x00, 0x80, 0xd6, 0xd4, 0x40, 0x20, 0x06, 0x20, 0x00, 0x01, 0xe0, 0x3f];
        let raw = lzf(&b, 16).unwrap();
        assert_eq!(raw.len(), 16);
        assert_eq!(le_f64(&raw, 0), 21338.0);
        assert_eq!(le_f64(&raw, 1), 0.5);
    }

    #[test]
    fn test_run_length() {
        // first point 3; skip 0 width 1; 4; skip 8; 6; width 2; 131
        let mut b = (-3i32).to_le_bytes().to_vec();
        b.extend((-1i32).to_le_bytes());
        b.extend([0x04, 0xdf, 0x06, 0xfe, 0x83, 0x00]);
        let v = run_length(&b, 20).unwrap();
        assert_eq!(v[3], 4);
        assert_eq!(v[12], 6);
        assert_eq!(v[13], 131);
        assert_eq!(v.iter().filter(|x| **x != 0).count(), 3);
    }

    #[test]
    fn test_kept() {
        assert_eq!(kept(&[0, 0, 0, 5, 0, 0, 0, 0]), vec![2, 3, 4]);
    }
}
