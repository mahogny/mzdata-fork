//! Spectrum packet layouts of older instruments (ion traps, single and triple
//! quadrupoles): layouts 1 and 15 (fixed 8 byte peaks), 14 and 16 (profile on
//! a regular mass grid) and 24 (float peaks).
//!
//! No instrument files with layouts 0, 2, 5 or 17 have been available.
//! Layouts 2 and 17 are checked against synthetic files written by Thermo's
//! own library (identical to its reader). Layouts 0 and 5 cannot be written
//! that way, are implemented from the format description alone, and decoding
//! them logs a one-time warning (see [`validated`]).
//!
//! Layout 0 is layout 14 without the intensity exponent. Layout 2 holds one
//! 16 byte record per peak: a flag byte (0x80: intensity << 8), a 24-bit
//! intensity, the upper 6 bytes of an f64 mass (the lower 2 bytes are zero),
//! a peak width byte, a peak flag byte (0x10 reference, 0x20 exception) and
//! a 32 bit time. Layout 5 packs two peaks into each 10 byte record: peak
//! 2k uses bytes 0-1 for its intensity and 4-6 for its mass, peak 2k+1 bytes
//! 2-3 and 7-9. The intensity is a 13 bit mantissa ((b1 << 5) + (b0 >> 3))
//! times 4^(b0 & 7); the mass is a 24 bit value / 1024 put through the scan's
//! mass calibration polynomial, and peaks whose mass is below the previous
//! kept peak are dropped. Layout 17 is layout 24 with 8 byte (mass,
//! intensity) records, no flag bytes, and segments always split by range.
//!
//! Layouts 1 and 15 start at the scan's data offset and hold as many 8 byte
//! records as the scan index's packet count. Each record is a flag byte, a
//! 24-bit intensity (little endian), the integer part of the mass (u16) and
//! the fraction of the mass in units of 1/65536 (u16).
//!
//! Layouts 16 and 24 are followed by a segment table of `packet count`
//! entries, which the scan's data offset points at. An entry is the data
//! position (u32), the segment's low and high mass (f32), and the mass step
//! (f64); from revision 64 on it also holds a 64 bit data position, which
//! supersedes the 32 bit one. The first entry's position is the start of the
//! scan's data (relative to the packet area); the positions of later entries
//! are relative to that start. The last entry closes the table and does not
//! describe a segment.

use std::io;

use super::bytes::{rd_f32, rd_f64, rd_i64, rd_u16, rd_u32, ByteSource};
use super::packets::Points;

/// Peaks with a flag byte, 24-bit intensity and 16.16 fixed point mass.
pub const LOW_RES: u32 = 1;
/// As [`LOW_RES`] with a base-8 intensity exponent in the flag byte.
pub const LOW_RES_2: u32 = 15;
/// Profile on a regular mass grid per segment, with marked 32 bit words.
pub const PROFILE_2: u32 = 14;
/// Profile intensities on a regular mass grid per segment.
pub const PROFILE_3: u32 = 16;
/// Float (mass, intensity) peaks with a trailing flag byte array.
pub const LOW_RES_4: u32 = 24;
/// As [`PROFILE_2`] without the intensity exponent. Not validated.
pub const PROFILE: u32 = 0;
/// 16 byte peaks with a 48 bit truncated f64 mass. Validated on synthetic files only.
pub const HIGH_RES: u32 = 2;
/// Two calibrated peaks per 10 byte record. Not validated.
pub const STANDARD_ACCURACY: u32 = 5;
/// Float (mass, intensity) peaks in segments. Validated on synthetic files only.
pub const LOW_RES_3: u32 = 17;

/// Whether this module decodes the layout.
pub fn supported(layout: u32) -> bool {
    matches!(
        layout,
        LOW_RES | LOW_RES_2 | PROFILE_2 | PROFILE_3 | LOW_RES_4 | PROFILE | HIGH_RES | STANDARD_ACCURACY | LOW_RES_3
    )
}

/// Whether the decoder for the layout has been checked against files
/// (identical output to Thermo's own reader): instrument files, or for
/// layouts 2 and 17 synthetic files written by Thermo's library.
pub fn validated(layout: u32) -> bool {
    matches!(layout, LOW_RES | LOW_RES_2 | PROFILE_2 | PROFILE_3 | LOW_RES_4 | HIGH_RES | LOW_RES_3)
}

/// Log, once per layout and process, that an unvalidated decoder is used.
fn warn_unvalidated(layout: u32) {
    use std::sync::atomic::{AtomicU32, Ordering};
    static WARNED: AtomicU32 = AtomicU32::new(0);
    if validated(layout) || layout >= 32 {
        return;
    }
    let bit = 1u32 << layout;
    if WARNED.fetch_or(bit, Ordering::Relaxed) & bit == 0 {
        log::warn!(
            "Thermo RAW packet layout {layout} is decoded by an implementation that has not been \
             tested on real data (no test files were available). Please check the peaks, and \
             consider reporting the result and sharing a sample file."
        );
    }
}

#[derive(Debug, Clone, Copy)]
struct SegmentEntry {
    pos: i64,
    low: f32,
    high: f32,
    step: f64,
}

fn entry_size(revision: u16) -> usize {
    if revision <= 63 {
        20
    } else {
        28
    }
}

fn read_bytes(src: &dyn ByteSource, offset: u64, n: usize) -> io::Result<Vec<u8>> {
    let mut b = vec![0u8; n];
    src.read_at(offset, &mut b)?;
    Ok(b)
}

fn read_segment_table(src: &dyn ByteSource, offset: u64, count: usize, revision: u16) -> io::Result<Vec<SegmentEntry>> {
    let size = entry_size(revision);
    let b = read_bytes(src, offset, count * size)?;
    Ok(b.chunks_exact(size)
        .map(|e| SegmentEntry {
            pos: if size == 20 { rd_u32(e, 0) as i64 } else { rd_i64(e, 20) },
            low: rd_f32(e, 4),
            high: rd_f32(e, 8),
            step: rd_f64(e, 12),
        })
        .collect())
}

fn bad(msg: String) -> io::Error {
    io::Error::new(io::ErrorKind::InvalidData, msg)
}

/// Decode a scan. `packet_area` is the file offset of the device's packet
/// area, `data_offset` the scan's offset within it and `count` the scan
/// index's packet count. `mass_calibrators` (the scan's own calibration
/// polynomial, constant term first) is used by layout 5 only.
pub fn decode(
    src: &dyn ByteSource,
    layout: u32,
    packet_area: u64,
    data_offset: u64,
    count: usize,
    revision: u16,
    mass_calibrators: &[f64],
) -> io::Result<Points> {
    warn_unvalidated(layout);
    let mut out = Points::default();
    match layout {
        HIGH_RES => {
            let b = read_bytes(src, packet_area + data_offset, count * 16)?;
            for r in b.chunks_exact(16) {
                let raw = u32::from_le_bytes([r[1], r[2], r[3], 0]);
                let intensity = if r[0] & 0x80 != 0 { raw << 8 } else { raw };
                let mut m = [0u8; 8];
                m[2..].copy_from_slice(&r[4..10]);
                out.mz.push(f64::from_le_bytes(m));
                out.intensity.push(intensity as f64);
            }
            out.segment_lengths.push(out.mz.len());
        }
        STANDARD_ACCURACY => {
            if count == 0 {
                return Ok(out);
            }
            if mass_calibrators.is_empty() {
                return Err(bad("layout 5 scan without mass calibration".into()));
            }
            let b = read_bytes(src, packet_area + data_offset, 10 * count.div_ceil(2))?;
            let mut last = f64::NEG_INFINITY;
            for i in 0..count {
                let r = &b[10 * (i / 2)..];
                let (ib, mb) = if i % 2 == 0 { (0, 4) } else { (2, 7) };
                let mantissa = ((r[ib + 1] as u32) << 5) + (r[ib] as u32 >> 3);
                let intensity = mantissa * (1u32 << (2 * (r[ib] & 7) as u32));
                let x = u32::from_le_bytes([r[mb], r[mb + 1], r[mb + 2], 0]) as f64 / 1024.0;
                let mz = mass_calibrators.iter().rev().fold(0.0, |acc, c| acc * x + c);
                if mz >= last {
                    out.mz.push(mz);
                    out.intensity.push(intensity as f64);
                    last = mz;
                }
            }
            out.segment_lengths.push(out.mz.len());
        }
        LOW_RES | LOW_RES_2 => {
            let b = read_bytes(src, packet_area + data_offset, count * 8)?;
            for r in b.chunks_exact(8) {
                let flags = r[0];
                let raw = u32::from_le_bytes([r[1], r[2], r[3], 0]);
                let intensity = if layout == LOW_RES {
                    if flags & 0x80 != 0 {
                        raw << 8
                    } else {
                        raw
                    }
                } else {
                    // exponent base 8 in the low 3 bits; 32 bit arithmetic
                    raw.wrapping_mul(1u32 << (3 * (flags & 7) as u32))
                };
                let mz = rd_u16(r, 4) as f64 + rd_u16(r, 6) as f64 / 65536.0;
                out.mz.push(mz);
                out.intensity.push(intensity as f64);
            }
            out.segment_lengths.push(out.mz.len());
        }
        PROFILE | PROFILE_2 | PROFILE_3 | LOW_RES_3 | LOW_RES_4 => {
            if count < 2 {
                return Ok(out);
            }
            let table = read_segment_table(src, packet_area + data_offset, count, revision)?;
            let start = table[0].pos;
            if start < 0 || start as u64 > data_offset {
                return Err(bad(format!("segment table data start {start} beyond table at {data_offset}")));
            }
            let start = packet_area + start as u64;
            let segments = &table[..count - 1];
            if layout == PROFILE || layout == PROFILE_2 {
                let mut rel = 0i64;
                for (i, seg) in segments.iter().enumerate() {
                    let next = table[i + 1].pos;
                    let n = ((next - rel) / 4).max(0) as usize;
                    let b = read_bytes(src, start + rel as u64, n * 4)?;
                    let word = |k: usize| rd_u32(&b, 4 * k);
                    let marked = (0..n).filter(|&k| word(k) & 0x8000_0000 != 0).count();
                    let before = out.mz.len();
                    let mut emitted = 0;
                    let mut mz = seg.low as f64;
                    for k in 1..n {
                        if emitted >= marked {
                            break;
                        }
                        let w = word(k);
                        if w & 0x8000_0000 != 0 {
                            let scale = if layout == PROFILE_2 { 1u64 << (3 * ((w >> 28) & 3)) } else { 1 };
                            out.mz.push(mz);
                            out.intensity.push(((w & 0x0FFF_FFFF) as u64 * scale) as f64);
                            emitted += 1;
                        }
                        mz += seg.step;
                    }
                    out.segment_lengths.push(out.mz.len() - before);
                    rel += 4 * n as i64;
                }
            } else if layout == PROFILE_3 {
                let mut rel = 0i64;
                for (i, seg) in segments.iter().enumerate() {
                    let next = table[i + 1].pos;
                    let n = ((next - rel) / 4).max(0) as usize;
                    let b = read_bytes(src, start + rel as u64, n * 4)?;
                    let mut mz = seg.low as f64;
                    for k in 0..n {
                        out.mz.push(mz);
                        out.intensity.push(rd_f32(&b, 4 * k) as f64);
                        mz += seg.step;
                    }
                    out.segment_lengths.push(n);
                    rel += 4 * n as i64;
                }
            } else {
                let record = if layout == LOW_RES_4 { 9 } else { 8 };
                let total = (packet_area + data_offset - start) as usize / record;
                let b = read_bytes(src, start, total * 8)?;
                let mass = |k: usize| rd_f32(&b, 8 * k);
                // A closing entry with low mass -1 means segments are split at
                // the midpoint between neighbouring ranges rather than by the
                // ranges themselves (layout 24 only).
                let split_midway = layout == LOW_RES_4 && (table[count - 1].low - -1.0f32).abs() < 0.01;
                let mut k = 0;
                for (i, seg) in segments.iter().enumerate() {
                    let first = k;
                    if split_midway {
                        let limit = if i + 1 == segments.len() {
                            seg.high + 100.0
                        } else {
                            (seg.high + segments[i + 1].low) / 2.0
                        };
                        while k < total && mass(k) <= limit {
                            k += 1;
                        }
                    } else {
                        while k < total && mass(k) >= seg.low && mass(k) <= seg.high {
                            k += 1;
                        }
                    }
                    for j in first..k {
                        out.mz.push(mass(j) as f64);
                        out.intensity.push(rd_f32(&b, 8 * j + 4) as f64);
                    }
                    out.segment_lengths.push(k - first);
                }
            }
        }
        _ => {
            return Err(io::Error::new(
                io::ErrorKind::Unsupported,
                format!("packet layout {layout} not supported"),
            ))
        }
    }
    Ok(out)
}

#[cfg(test)]
mod tests {
    //! Synthetic packets built from the format description, for the layouts
    //! without real test files.
    use super::*;

    fn entry(pos: u32, low: f32, high: f32, step: f64) -> Vec<u8> {
        let mut e = pos.to_le_bytes().to_vec();
        e.extend(low.to_le_bytes());
        e.extend(high.to_le_bytes());
        e.extend(step.to_le_bytes());
        e
    }

    #[test]
    fn test_profile_layout_0() {
        let mut b = Vec::new();
        for w in [0u32, 0x9000_0005, 3, 0x8000_0007] {
            b.extend(w.to_le_bytes());
        }
        b.extend(entry(0, 100.0, 110.0, 0.5));
        b.extend(entry(16, 0.0, 0.0, 0.0));
        let p = decode(&b, PROFILE, 0, 16, 2, 63, &[]).unwrap();
        // the exponent bits are not used by this layout
        assert_eq!(p.mz, vec![100.0, 101.0]);
        assert_eq!(p.intensity, vec![5.0, 7.0]);
        assert_eq!(p.segment_lengths, vec![2]);
    }

    #[test]
    fn test_high_res_layout_2() {
        let mass = 123.456f64.to_le_bytes();
        let mut r = vec![0x80, 0x02, 0x01, 0x00];
        r.extend(&mass[2..]);
        r.extend([0, 0x10, 0, 0, 0, 0]);
        let p = decode(&r, HIGH_RES, 0, 0, 1, 63, &[]).unwrap();
        assert_eq!(p.intensity, vec![(0x0102 << 8) as f64]);
        assert!((p.mz[0] - 123.456).abs() < 1e-9);
        assert_eq!(p.mz[0].to_le_bytes()[..2], [0, 0]);
    }

    #[test]
    fn test_standard_accuracy_layout_5() {
        let mut b = vec![0u8; 20];
        // peak 0: mantissa (2 << 5) + 3, exponent 1 (x4), raw mass 1024
        b[0] = (3 << 3) | 1;
        b[1] = 2;
        b[4..7].copy_from_slice(&[0, 4, 0]);
        // peak 1: mantissa 1 << 5, raw mass 2048
        b[3] = 1;
        b[7..10].copy_from_slice(&[0, 8, 0]);
        // peak 2: mass below the previous peak, dropped
        b[10] = 1 << 3;
        b[14..17].copy_from_slice(&[0, 2, 0]);
        let p = decode(&b, STANDARD_ACCURACY, 0, 0, 3, 63, &[1.0, 2.0]).unwrap();
        assert_eq!(p.mz, vec![3.0, 5.0]);
        assert_eq!(p.intensity, vec![268.0, 32.0]);
        assert!(decode(&b, STANDARD_ACCURACY, 0, 0, 3, 63, &[]).is_err());
    }

    #[test]
    fn test_low_res_layout_17() {
        let mut b = Vec::new();
        for (m, i) in [(100.0f32, 1.0f32), (200.0, 2.0), (300.0, 3.0)] {
            b.extend(m.to_le_bytes());
            b.extend(i.to_le_bytes());
        }
        b.extend(entry(0, 50.0, 250.0, 0.0));
        b.extend(entry(0, 250.0, 350.0, 0.0));
        // a closing low mass of -1 has no meaning in this layout
        b.extend(entry(24, -1.0, 0.0, 0.0));
        let p = decode(&b, LOW_RES_3, 0, 24, 3, 63, &[]).unwrap();
        assert_eq!(p.mz, vec![100.0, 200.0, 300.0]);
        assert_eq!(p.intensity, vec![1.0, 2.0, 3.0]);
        assert_eq!(p.segment_lengths, vec![2, 1]);
    }
}
