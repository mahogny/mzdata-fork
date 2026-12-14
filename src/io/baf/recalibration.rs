//! Recalibrations stored in `calibration.sqlite`, next to `analysis.baf`.
//!
//! DataAnalysis (and other tools: the `Source` column also names `nupf`)
//! writes a calibration state to this database each time the data are
//! recalibrated. A state has digitizer constants (`DigitizerConstants`),
//! a set of calibrations (`FrameMzCalibration`, the columns of TSF model 2
//! without the temperature terms; `C3` and `C4` are not used) and a map from spectrum id to calibration
//! (`FrameMzCalibrationMapping`, where a "frame" is a BAF spectrum).
//!
//! Bruker's converters (Baf2Sql, CompassXport) use the state with the
//! highest id. Checked against their output: a run whose single state is
//! model 2 gives identical m/z, and a run with four states (three of model
//! 1, the last of model 2) agrees with the last to $1.2 \cdot 10^{-7}$
//! relative (one f32 step). Only the layout seen there is accepted: model
//! 2, no reference calibrators, every spectrum mapped.
use std::collections::HashMap;
use std::io;
use std::path::Path;

use rusqlite::{types::ValueRef, Connection, OpenFlags};

use super::file::MzCorrection;

/// File name of the database, in the `.d` directory.
pub const CALIBRATION_FILE: &str = "calibration.sqlite";

/// A spectrum's calibration from `calibration.sqlite`: `tof = index *
/// timebase + delay`, solved for m/z from `tof = c0 + sqrt(1e12 / c1)
/// sqrt(m) + c2 m` (no temperature compensation), then the polynomial
/// correction.
#[derive(Debug, Clone, PartialEq)]
pub struct Recalibration {
    /// The `CalibrationState` id it belongs to.
    pub state: i64,
    pub delay: f64,
    pub timebase: f64,
    pub c0: f64,
    pub c1: f64,
    pub c2: f64,
    pub correction: MzCorrection,
}

fn sql_err(e: rusqlite::Error) -> io::Error {
    io::Error::new(io::ErrorKind::InvalidData, format!("{CALIBRATION_FILE}: {e}"))
}

pub(super) fn unsupported(msg: impl std::fmt::Display) -> io::Error {
    io::Error::new(
        io::ErrorKind::Unsupported,
        format!("{CALIBRATION_FILE}: {msg}; open with `BafOptions {{ apply_recalibration: false, .. }}` to use the acquisition calibration"),
    )
}

fn real(v: ValueRef<'_>) -> Option<f64> {
    match v {
        ValueRef::Real(x) => Some(x),
        ValueRef::Integer(i) => Some(i as f64),
        _ => None,
    }
}

/// Read the latest calibration state of the database in `dir`, as a map from
/// spectrum id. `None` if there is no database or it has no state.
pub fn read_latest(dir: &Path) -> io::Result<Option<(i64, HashMap<u32, Recalibration>)>> {
    let path = dir.join(CALIBRATION_FILE);
    if !path.is_file() {
        return Ok(None);
    }
    let con = Connection::open_with_flags(&path, OpenFlags::SQLITE_OPEN_READ_ONLY).map_err(sql_err)?;
    let meta: HashMap<String, String> = con
        .prepare("SELECT Key, Value FROM GlobalMetadata")
        .and_then(|mut s| s.query_map([], |r| Ok((r.get(0)?, r.get(1)?)))?.collect())
        .map_err(sql_err)?;
    let schema = (meta.get("SchemaType").map(String::as_str), meta.get("SchemaVersionMajor").map(String::as_str));
    if schema != (Some("CALIBRATION_SQLITE"), Some("1")) {
        return Err(unsupported(format!("schema {schema:?}")));
    }
    let state: Option<i64> = con.query_row("SELECT max(Id) FROM CalibrationState", [], |r| r.get(0)).map_err(sql_err)?;
    let Some(state) = state else { return Ok(None) };

    let (pos, neg, frames): (Option<i64>, Option<i64>, i64) = con
        .query_row(
            "SELECT PositiveReferenceCalibratorId, NegativeReferenceCalibratorId, HasFrameCalibrators FROM CalibrationState WHERE Id = ?1",
            [state],
            |r| Ok((r.get(0)?, r.get(1)?, r.get(2)?)),
        )
        .map_err(sql_err)?;
    let refs: i64 = con
        .query_row("SELECT count(*) FROM RefMzCalibration WHERE CalibrationState = ?1", [state], |r| r.get(0))
        .map_err(sql_err)?;
    if pos.is_some() || neg.is_some() || refs != 0 || frames != 1 {
        return Err(unsupported(format!(
            "calibration state {state} with reference calibrators or without frame calibrators"
        )));
    }

    let (timebase, delay): (f64, f64) = con
        .query_row(
            "SELECT DigitizerTimebase, DigitizerDelay FROM DigitizerConstants WHERE CalibrationState = ?1",
            [state],
            |r| Ok((r.get(0)?, r.get(1)?)),
        )
        .map_err(sql_err)?;

    let mut calibrations = HashMap::new();
    let mut stmt = con
        .prepare(
            "SELECT Id, ModelType, C0, C1, C2, C3, C4, C5, C6, C7, C8, C9, C10, C11, C12, C13, C14 \
             FROM FrameMzCalibration WHERE CalibrationState = ?1",
        )
        .map_err(sql_err)?;
    let mut rows = stmt.query([state]).map_err(sql_err)?;
    while let Some(r) = rows.next().map_err(sql_err)? {
        let id: i64 = r.get(0).map_err(sql_err)?;
        let model: i64 = r.get(1).map_err(sql_err)?;
        let c: Vec<Option<f64>> = (0..15).map(|k| r.get_ref(2 + k).map(real)).collect::<Result<_, _>>().map_err(sql_err)?;
        if model != 2 {
            return Err(unsupported(format!("calibration model {model} (only model 2 was checked)")));
        }
        let bad = || unsupported(format!("calibration {id} of state {state} of an unknown layout"));
        // C3 and C4 are near C0 and C2 but not always equal to them (like
        // the second c0, c2 pair of the BAF chunk); the converters' output
        // matches without them
        let [Some(c0), Some(c1), Some(c2), Some(low), Some(high), Some(n)] = [c[0], c[1], c[2], c[5], c[6], c[7]] else {
            return Err(bad());
        };
        if n < 0.0 || n > 7.0 || n.fract() != 0.0 {
            return Err(bad());
        }
        let coefficients = c[8..8 + n as usize].iter().copied().collect::<Option<Vec<f64>>>().ok_or_else(bad)?;
        let correction = MzCorrection { low, high, coefficients };
        calibrations.insert(id, Recalibration { state, delay, timebase, c0, c1, c2, correction });
    }
    drop(rows);

    let mut map = HashMap::new();
    let mut stmt = con
        .prepare("SELECT FrameId, FrameMzCalibrationId FROM FrameMzCalibrationMapping WHERE CalibrationState = ?1")
        .map_err(sql_err)?;
    let mut rows = stmt.query([state]).map_err(sql_err)?;
    while let Some(r) = rows.next().map_err(sql_err)? {
        let frame: i64 = r.get(0).map_err(sql_err)?;
        let id: i64 = r.get(1).map_err(sql_err)?;
        let cal = calibrations
            .get(&id)
            .ok_or_else(|| io::Error::new(io::ErrorKind::InvalidData, format!("{CALIBRATION_FILE}: no calibration {id} in state {state}")))?;
        let frame = u32::try_from(frame)
            .map_err(|_| io::Error::new(io::ErrorKind::InvalidData, format!("{CALIBRATION_FILE}: frame id {frame}")))?;
        map.insert(frame, cal.clone());
    }
    Ok(Some((state, map)))
}
