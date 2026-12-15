//! Nominal-mass profile scans with sparse counts on a piecewise m/z grid.
use std::io;

use super::wiff::{invalid, Block};

struct Segment {
    start: f64,
    step: f64,
    scale: f64,
    ticks: u64,
}

fn take<const N: usize>(input: &mut &[u8]) -> io::Result<[u8; N]> {
    let (value, rest) = input
        .split_at_checked(N)
        .ok_or_else(|| invalid("truncated SCIEX grid scan"))?;
    *input = rest;
    Ok(value.try_into().unwrap())
}

pub(super) fn profile(mut bytes: &[u8]) -> io::Result<(Vec<f64>, Vec<f32>)> {
    if i32::from_le_bytes(take(&mut bytes)?) != -2 {
        return Err(invalid("unexpected SCIEX grid scan marker"));
    }
    let count = u32::from_le_bytes(take(&mut bytes)?) as usize;
    if count == 0 || count > bytes.len() / 32 {
        return Err(invalid("invalid SCIEX grid segment count"));
    }
    let mut segments = Vec::with_capacity(count);
    for _ in 0..count {
        let start = f64::from_le_bytes(take(&mut bytes)?);
        let end = f64::from_le_bytes(take(&mut bytes)?);
        let step = f64::from_le_bytes(take(&mut bytes)?);
        let scale = f64::from_le_bytes(take(&mut bytes)?);
        let ticks = (end - start) / step;
        if !start.is_finite()
            || !end.is_finite()
            || !step.is_finite()
            || step <= 0.0
            || !scale.is_finite()
            || scale <= 0.0
            || !(0.0..=f64::from(u32::MAX)).contains(&ticks)
        {
            return Err(invalid("invalid SCIEX grid calibration"));
        }
        segments.push(Segment {
            start,
            step,
            scale,
            ticks: ticks.floor() as u64,
        });
    }

    let expected = u32::from_le_bytes(take(&mut bytes)?) as usize;
    if expected > bytes.len().saturating_mul(2) {
        return Err(invalid("invalid SCIEX grid point count"));
    }
    let mut block = Block::default();
    let mut position = 0u64;
    let mut low_nibble = None;
    while block.points.len() < expected {
        let code = match low_nibble.take() {
            Some(code) => code,
            None => {
                let [byte] = take(&mut bytes)?;
                low_nibble = Some(byte & 15);
                byte >> 4
            }
        };
        let value = match code {
            0 | 8 => {
                low_nibble = None;
                let [literal] = take(&mut bytes)?;
                if literal != 0 {
                    u32::from(literal)
                } else {
                    u32::from_le_bytes(take(&mut bytes)?)
                }
            }
            9..=15 => u32::from(code - 8),
            _ => u32::from(code),
        };
        if code < 8 {
            block.points.push((position, value));
            position += 1;
        } else {
            position = position
                .checked_add(u64::from(value))
                .ok_or_else(|| invalid("SCIEX grid position overflow"))?;
        }
    }

    let mut profile = block.profile();
    if let (Some(&(first, _)), Some(&(last, _))) = (profile.first(), profile.last()) {
        if let Some(before) = first.checked_sub(1) {
            profile.insert(0, (before, 0));
        }
        if last < segments.iter().map(|s| s.ticks).sum() {
            profile.push((last + 1, 0));
        }
    }
    let mut segment = 0;
    let mut offset = 0;
    let mut mz = Vec::with_capacity(profile.len());
    let mut intensity = Vec::with_capacity(profile.len());
    for (tick, value) in profile {
        while segment + 1 < segments.len() && tick - offset >= segments[segment].ticks {
            offset += segments[segment].ticks;
            segment += 1;
        }
        let s = &segments[segment];
        if tick - offset > s.ticks {
            return Err(invalid("point outside SCIEX scan grid"));
        }
        mz.push(f64::from(
            (s.start + (tick - offset) as f64 * s.step) as f32,
        ));
        intensity.push((f64::from(value) * s.scale) as f32);
    }
    Ok((mz, intensity))
}
