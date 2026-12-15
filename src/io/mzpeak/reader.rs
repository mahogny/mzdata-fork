use std::collections::{BTreeMap, HashMap};
use std::io;
use std::marker::PhantomData;
use std::path::Path;

use arrow_array::{
    Array, Float32Array, Float64Array, Int32Array, Int64Array, StructArray, UInt32Array, UInt8Array,
};
use mzpeaks::{CentroidPeak, DeconvolutedPeak};
use parquet::file::statistics::Statistics;

use crate::io::{traits::ChromatogramSource, DetailLevel, OffsetIndex};
use crate::meta::{FileMetadataConfig, MSDataFileMetadata};
use crate::params::{Unit, Value, CURIE};
use crate::prelude::*;
use crate::spectrum::{
    ArrayType, BinaryArrayMap, BinaryDataArrayType, Chromatogram, ChromatogramDescription,
    ChromatogramType, DataArray, MultiLayerSpectrum, ScanEvent, ScanWindow, SignalContinuity,
    SpectrumDescription,
};

use super::archive::{Archive, Table};
use super::auxiliary::{merge, read_arrays};
use super::invalid;
use super::metadata::{
    file_metadata, parameter, polarity, read_precursors, read_products, Row, IMAGE_POSITIONS,
};

#[derive(Default)]
struct Signal {
    coordinates: Vec<Option<f64>>,
    intensity: Vec<f32>,
    intensity_unit: Option<Unit>,
    ms_levels: Vec<Option<i64>>,
    charges: Vec<Option<i32>>,
    mobility: Vec<f64>,
}

impl Signal {
    fn append(&mut self, other: &Self) -> io::Result<()> {
        if let Some(unit) = other.intensity_unit {
            self.set_intensity_unit(unit)?;
        }
        self.ms_levels.extend_from_slice(&other.ms_levels);
        self.charges.extend_from_slice(&other.charges);
        self.coordinates.extend_from_slice(&other.coordinates);
        self.intensity.extend_from_slice(&other.intensity);
        self.mobility.extend_from_slice(&other.mobility);
        Ok(())
    }

    fn set_intensity_unit(&mut self, unit: Unit) -> io::Result<()> {
        if self.intensity_unit.is_some_and(|previous| previous != unit) {
            return Err(invalid(
                "mzPeak signal changes intensity units within a trace",
            ));
        }
        self.intensity_unit = Some(unit);
        Ok(())
    }

    fn arrays(
        self,
        coordinate: ArrayType,
        mobility: Option<ArrayType>,
    ) -> io::Result<BinaryArrayMap> {
        let coordinates = interpolate(self.coordinates)?;
        let mut arrays = BinaryArrayMap::default();
        let unit = match coordinate {
            ArrayType::TimeArray => Unit::Minute,
            ArrayType::WavelengthArray => Unit::Nanometer,
            _ => Unit::MZ,
        };
        let mut x = DataArray::from_name_and_type(&coordinate, BinaryDataArrayType::Float64);
        x.unit = unit;
        x.extend(&coordinates).map_err(invalid)?;
        arrays.add(x);
        let mut y =
            DataArray::from_name_and_type(&ArrayType::IntensityArray, BinaryDataArrayType::Float32);
        y.unit = self.intensity_unit.unwrap_or(Unit::DetectorCounts);
        y.extend(&self.intensity).map_err(invalid)?;
        arrays.add(y);
        if !self.ms_levels.is_empty() && self.ms_levels.iter().all(Option::is_some) {
            let levels: Vec<_> = self.ms_levels.into_iter().flatten().collect();
            let mut array = DataArray::from_name_and_type(
                &ArrayType::nonstandard("ms level"),
                BinaryDataArrayType::Int64,
            );
            array.unit = Unit::from_accession("UO:0000186");
            array.extend(&levels).map_err(invalid)?;
            arrays.add(array);
        }
        if self.charges.iter().any(Option::is_some) {
            let charges: Vec<_> = self
                .charges
                .into_iter()
                .map(Option::unwrap_or_default)
                .collect();
            let mut array =
                DataArray::from_name_and_type(&ArrayType::ChargeArray, BinaryDataArrayType::Int32);
            array.extend(&charges).map_err(invalid)?;
            arrays.add(array);
        }
        if let Some(kind) = mobility.filter(|_| !self.mobility.iter().all(|v| v.is_nan())) {
            let mut array = DataArray::from_name_and_type(&kind, BinaryDataArrayType::Float64);
            array.extend(&self.mobility).map_err(invalid)?;
            arrays.add(array);
        }
        Ok(arrays)
    }
}

fn interpolate(values: Vec<Option<f64>>) -> io::Result<Vec<f64>> {
    let mut result = Vec::with_capacity(values.len());
    for (index, value) in values.iter().copied().enumerate() {
        let Some(value) = value else { continue };
        if result.len() != index {
            let low = *result
                .last()
                .ok_or_else(|| invalid("mzPeak signal starts with a null coordinate"))?;
            let start = result.len() - 1;
            let step = (value - low) / (index - start) as f64;
            result.extend((start + 1..index).map(|i| low + step * (i - start) as f64));
        }
        result.push(value);
    }
    if result.len() != values.len() {
        return Err(invalid("mzPeak signal ends with a null coordinate"));
    }
    Ok(result)
}

struct SignalTable {
    table: Table,
    ranges: Vec<Option<(u64, u64)>>,
    cache: Option<(usize, HashMap<usize, Signal>)>,
    index: &'static str,
    coord: &'static str,
    layout: Layout,
    mobility: Option<(&'static str, ArrayType)>,
    interpolate: bool,
    zero: bool,
    intensity_unit: Unit,
    alternate_intensities: Vec<(String, Unit)>,
    chromatogram_ms_level: bool,
    charge: bool,
}

#[derive(Clone, Copy)]
enum Layout {
    Point,
    Chunk,
}

fn numeric_list(row: Row<'_>, name: &str) -> io::Result<Vec<Option<f64>>> {
    let list = row
        .list(name)
        .ok_or_else(|| invalid(format!("missing mzPeak chunk column {name}")))?;
    let any = list.as_any();
    if let Some(array) = any.downcast_ref::<Float64Array>() {
        return Ok(array.iter().collect());
    }
    if let Some(array) = any.downcast_ref::<Float32Array>() {
        return Ok(array.iter().map(|value| value.map(f64::from)).collect());
    }
    Err(invalid(format!("invalid mzPeak numeric list {name}")))
}

fn numpress_data(row: Row<'_>, name: &str, linear: bool) -> io::Result<Vec<f64>> {
    let list = row
        .list(name)
        .ok_or_else(|| invalid(format!("missing mzPeak Numpress column {name}")))?;
    let bytes = list
        .as_any()
        .downcast_ref::<UInt8Array>()
        .filter(|v| v.null_count() == 0 && v.len() >= 8)
        .ok_or_else(|| invalid("invalid mzPeak Numpress buffer"))?;
    let mut decoded = Vec::new();
    if linear {
        numpress::decode_linear(bytes.values(), &mut decoded)
    } else {
        numpress::decode_slof(bytes.values(), &mut decoded)
    }
    .map_err(invalid)?;
    Ok(decoded)
}

fn decode_grid(row: Row<'_>, name: &str, delta_encoded: bool) -> io::Result<Vec<f64>> {
    let grid = row
        .nested(name)
        .ok_or_else(|| invalid("missing mzPeak grid"))?;
    let params = numeric_list(grid, "parameters")?
        .into_iter()
        .collect::<Option<Vec<_>>>()
        .ok_or_else(|| invalid("null mzPeak grid parameter"))?;
    let data = grid
        .list("indices")
        .ok_or_else(|| invalid("missing mzPeak grid indices"))?;
    let data = data
        .as_any()
        .downcast_ref::<UInt32Array>()
        .filter(|v| v.null_count() == 0)
        .ok_or_else(|| invalid("invalid mzPeak grid indices"))?;
    let mut previous = 0u32;
    data.values()
        .iter()
        .map(|&i| {
            let i = if delta_encoded {
                previous = previous
                    .checked_add(i)
                    .ok_or_else(|| invalid("mzPeak grid index overflow"))?;
                previous
            } else {
                i
            };
            let i = f64::from(i);
            let value = match (grid.string("grid_type"), params.as_slice()) {
                (Some("MS:1003824"), [offset, scale, divisor]) => (offset + i * scale) / divisor,
                (Some("MS:1003825"), [offset, scale, divisor]) => {
                    (offset + i * scale).powi(2) / divisor
                }
                (Some("MS:9999001"), [c6, c7, offset, scale]) => {
                    1.0 / (c6 + c7 / (offset + scale * i))
                }
                (Some("MS:9999002"), [t0, beta, c2, c3, c4, scale, offset]) => {
                    let t = offset + scale * i - t0;
                    let mut root = t / beta;
                    // The time of flight is modeled as a cubic in sqrt(m/z + c4).
                    for _ in 0..8 {
                        let slope = beta + root * (2.0 * c2 + 3.0 * c3 * root);
                        if slope == 0.0 {
                            break;
                        }
                        root -= (root * (beta + root * (c2 + c3 * root)) - t) / slope;
                    }
                    root * root - c4
                }
                (kind, _) => {
                    return Err(io::Error::new(
                        io::ErrorKind::Unsupported,
                        format!("unsupported mzPeak grid {kind:?}"),
                    ))
                }
            };
            if !value.is_finite() {
                return Err(invalid("non-finite mzPeak grid coordinate"));
            }
            Ok(value)
        })
        .collect()
}

impl SignalTable {
    fn new(table: Table, axis: ArrayType) -> io::Result<Self> {
        let (index, coord) = match axis {
            ArrayType::TimeArray => ("chromatogram_index", "time"),
            ArrayType::WavelengthArray => ("wavelength_spectrum_index", "wavelength"),
            _ => ("spectrum_index", "mz"),
        };
        let schema = table.metadata.schema();
        let (layout, column) = if let Ok(point) = schema.field_with_name("point") {
            (Layout::Point, point)
        } else {
            (
                Layout::Chunk,
                schema.field_with_name("chunk").map_err(invalid)?,
            )
        };
        let arrow_schema::DataType::Struct(fields) = column.data_type() else {
            return Err(invalid("invalid mzPeak signal column"));
        };
        let transform = |name| {
            fields
                .find(name)
                .and_then(|(_, field)| field.metadata().get("transform"))
                .map(String::as_str)
        };
        let chunk_field = format!("{coord}_chunk_values");
        let axis_field = if matches!(layout, Layout::Chunk) {
            &chunk_field
        } else {
            coord
        };
        let interpolate = match transform(axis_field) {
            None => false,
            Some("MS:1003902") => true,
            _ => {
                return Err(io::Error::new(
                    io::ErrorKind::Unsupported,
                    "unsupported mzPeak coordinate transform",
                ))
            }
        };
        let zero = match transform("intensity") {
            None => false,
            Some("MS:1003901") => true,
            _ => {
                return Err(io::Error::new(
                    io::ErrorKind::Unsupported,
                    "unsupported mzPeak intensity transform",
                ))
            }
        };
        let mobility = [
            (
                "mean_inverse_reduced_ion_mobility",
                ArrayType::MeanInverseReducedIonMobilityArray,
            ),
            (
                "raw_inverse_reduced_ion_mobility",
                ArrayType::RawInverseReducedIonMobilityArray,
            ),
            ("mean_drift_time", ArrayType::MeanDriftTimeArray),
            ("raw_drift_time", ArrayType::RawDriftTimeArray),
        ]
        .into_iter()
        .find(|(name, _)| {
            fields.find(name).is_some() || fields.find(&format!("{name}_grid")).is_some()
        });
        let signal_unit = |field: &arrow_schema::Field| {
            field
                .metadata()
                .get("unit")
                .map_or(Unit::DetectorCounts, |unit| Unit::from_accession(unit))
        };
        let intensity_unit = fields
            .find("intensity")
            .map_or(Unit::DetectorCounts, |(_, field)| signal_unit(field));
        let alternate_intensities = fields
            .iter()
            .filter(|field| {
                field.name() != "intensity"
                    && field
                        .metadata()
                        .get("array_accession")
                        .is_some_and(|cv| cv == "MS:1000515")
            })
            .map(|field| (field.name().clone(), signal_unit(field)))
            .collect();
        let chromatogram_ms_level = coord == "time" && fields.find("ms_level").is_some();
        let charge = fields.find("charge").is_some();
        let schema = table.metadata.parquet_schema();
        let column = schema
            .columns()
            .iter()
            .position(|c| c.name() == index)
            .ok_or_else(|| invalid("missing mzPeak point index column"))?;
        let ranges = table
            .metadata
            .metadata()
            .row_groups()
            .iter()
            .map(|g| match g.column(column).statistics() {
                Some(Statistics::Int64(stats)) => {
                    Some((*stats.min_opt()? as u64, *stats.max_opt()? as u64))
                }
                _ => None,
            })
            .collect();
        Ok(Self {
            table,
            ranges,
            cache: None,
            index,
            coord,
            layout,
            mobility,
            interpolate,
            zero,
            intensity_unit,
            alternate_intensities,
            chromatogram_ms_level,
            charge,
        })
    }

    fn append_points(&self, row: Row<'_>, signal: &mut Signal) -> io::Result<()> {
        let x = row.float(self.coord);
        let mut intensity = row.float("intensity").map(|y| (y, self.intensity_unit));
        for (column, unit) in &self.alternate_intensities {
            if let Some(y) = row.float(column) {
                if intensity.replace((y, *unit)).is_some() {
                    return Err(invalid("multiple mzPeak intensity values for one point"));
                }
            }
        }
        if (x.is_none() && !self.interpolate) || (intensity.is_none() && !self.zero) {
            return Err(invalid(
                "null mzPeak signal value without a matching transform",
            ));
        }
        signal.coordinates.push(x);
        if let Some((y, unit)) = intensity {
            signal.set_intensity_unit(unit)?;
            signal.intensity.push(y as f32);
        } else {
            signal.intensity.push(0.0);
        }
        if self.chromatogram_ms_level {
            signal.ms_levels.push(row.integer("ms_level"));
        }
        if self.charge {
            signal.charges.push(
                row.integer("charge")
                    .map(i32::try_from)
                    .transpose()
                    .map_err(invalid)?,
            );
        }
        if let Some((name, _)) = self.mobility {
            signal.mobility.push(row.float(name).unwrap_or(f64::NAN));
        }
        Ok(())
    }

    fn append_chunk(&self, row: Row<'_>, signal: &mut Signal) -> io::Result<()> {
        let encoding = row.string("chunk_encoding");
        let mut unit = self.intensity_unit;
        let mut intensity = if row.column("intensity_numpress_slof_bytes").is_some() {
            numpress_data(row, "intensity_numpress_slof_bytes", false)?
                .into_iter()
                .map(Some)
                .collect()
        } else if row.list("intensity").is_some() {
            numeric_list(row, "intensity")?
        } else {
            Vec::new()
        };
        for (column, alternate_unit) in &self.alternate_intensities {
            if row.list(column).is_none() {
                continue;
            }
            let alternate = numeric_list(row, column)?;
            if alternate.iter().any(Option::is_some) {
                if intensity.iter().any(Option::is_some) {
                    return Err(invalid("multiple mzPeak intensity arrays for one chunk"));
                }
                intensity = alternate;
                unit = *alternate_unit;
            }
        }
        signal.set_intensity_unit(unit)?;
        let coordinates = match encoding {
            Some("MS:1003826") => decode_grid(row, &format!("{}_grid", self.coord), true)?
                .into_iter()
                .map(Some)
                .collect(),
            Some("MS:1002312") if self.coord == "mz" => {
                numpress_data(row, "mz_numpress_linear_bytes", true)?
                    .into_iter()
                    .map(Some)
                    .collect()
            }
            Some("MS:1000576" | "MS:1003089") => {
                let start = row
                    .float(&format!("{}_chunk_start", self.coord))
                    .ok_or_else(|| invalid("missing mzPeak chunk start"))?;
                let values = numeric_list(row, &format!("{}_chunk_values", self.coord))?;
                let mut decoded = Vec::with_capacity(intensity.len());
                let starts_with_value = values.len().checked_add(1) == Some(intensity.len());
                if starts_with_value {
                    decoded.push(Some(start));
                }
                let mut previous = if starts_with_value { start } else { 0.0 };
                for v in values {
                    let v = v.map(|value| {
                        if encoding == Some("MS:1003089") {
                            previous + value
                        } else {
                            value
                        }
                    });
                    previous = v.unwrap_or_default();
                    decoded.push(v);
                }
                decoded
            }
            _ => {
                return Err(io::Error::new(
                    io::ErrorKind::Unsupported,
                    format!("unsupported mzPeak chunk encoding {encoding:?}"),
                ))
            }
        };
        if coordinates.len() != intensity.len() {
            return Err(invalid("mismatched mzPeak chunk array lengths"));
        }
        if self.charge {
            if let Some(list) = row.list("charge") {
                let values = list
                    .as_any()
                    .downcast_ref::<Int32Array>()
                    .filter(|values| values.len() == coordinates.len())
                    .ok_or_else(|| invalid("invalid mzPeak chunk charge array"))?;
                signal.charges.extend(values.iter());
            } else {
                signal
                    .charges
                    .extend(std::iter::repeat_n(None, coordinates.len()));
            }
        }
        if self.chromatogram_ms_level {
            if let Some(list) = row.list("ms_level") {
                let values = list
                    .as_any()
                    .downcast_ref::<Int64Array>()
                    .filter(|values| values.len() == coordinates.len())
                    .ok_or_else(|| invalid("invalid mzPeak chunk MS level array"))?;
                signal.ms_levels.extend(values.iter());
            } else {
                signal
                    .ms_levels
                    .extend(std::iter::repeat_n(None, coordinates.len()));
            }
        }
        let intensity_len = intensity.len();
        signal.coordinates.extend(coordinates);
        signal
            .intensity
            .extend(intensity.into_iter().map(|v| v.unwrap_or_default() as f32));
        if let Some((name, _)) = self.mobility {
            let mobility = if row.column(name).is_some() {
                if row.list(name).is_some() {
                    numeric_list(row, name)?
                } else {
                    vec![None; intensity_len]
                }
            } else {
                decode_grid(row, &format!("{name}_grid"), false)?
                    .into_iter()
                    .map(Some)
                    .collect()
            };
            if mobility.len() + signal.mobility.len() != signal.coordinates.len() {
                return Err(invalid("mismatched mzPeak mobility chunk length"));
            }
            signal
                .mobility
                .extend(mobility.into_iter().map(|v| v.unwrap_or(f64::NAN)));
        }
        Ok(())
    }

    fn arrays(&mut self, index: usize, kind: ArrayType) -> io::Result<Option<BinaryArrayMap>> {
        let mut result = Signal::default();
        for group in 0..self.ranges.len() {
            if self.ranges[group].is_some_and(|(lo, hi)| !(lo..=hi).contains(&(index as u64))) {
                continue;
            }
            if self
                .cache
                .as_ref()
                .is_none_or(|(cached, _)| *cached != group)
            {
                let mut signals = HashMap::<usize, Signal>::new();
                for batch in self.table.batches(Some(vec![group]))? {
                    let batch = batch.map_err(invalid)?;
                    let name = match self.layout {
                        Layout::Point => "point",
                        Layout::Chunk => "chunk",
                    };
                    let values = batch
                        .column_by_name(name)
                        .and_then(|v| v.as_any().downcast_ref::<StructArray>())
                        .ok_or_else(|| invalid("missing mzPeak signal column"))?;
                    for i in 0..values.len() {
                        let row = Row(values, i);
                        let signal = signals.entry(row.index(self.index)?).or_default();
                        match self.layout {
                            Layout::Point => self.append_points(row, signal)?,
                            Layout::Chunk => self.append_chunk(row, signal)?,
                        }
                    }
                }
                self.cache = Some((group, signals));
            }
            if let Some(signal) = self
                .cache
                .as_ref()
                .and_then(|(_, signals)| signals.get(&index))
            {
                result.append(signal)?;
            }
        }
        if result.intensity.is_empty() {
            return Ok(None);
        }
        result
            .arrays(kind, self.mobility.as_ref().map(|(_, kind)| kind.clone()))
            .map(Some)
    }
}

struct SpectrumRow {
    key: usize,
    desc: SpectrumDescription,
    arrays: Vec<DataArray>,
    wavelength: bool,
}

fn spectrum_rows(
    archive: &Archive,
    entity: &str,
    wavelength: bool,
) -> io::Result<BTreeMap<usize, SpectrumRow>> {
    let mut spectra = BTreeMap::new();
    let mut precursors = read_precursors(archive, entity)?;
    let Some(spectrum_table) = archive.table(entity, "metadata")? else {
        return Ok(spectra);
    };
    spectrum_table.visit(|batch| {
        let rows = StructArray::from(batch.clone());
        for i in 0..rows.len() {
            let row = Row(&rows, i);
            let key = row.index("index")?;
            let arrays = read_arrays(row)?;
            let mut desc = SpectrumDescription {
                id: row
                    .string("id")
                    .ok_or_else(|| invalid("missing mzPeak spectrum ID"))?
                    .into(),
                ms_level: row
                    .integer("ms_level")
                    .and_then(|v| u8::try_from(v).ok())
                    .unwrap_or_default(),
                polarity: polarity(row.integer("scan_polarity")),
                signal_continuity: match row.string("spectrum_representation") {
                    Some("MS:1000127") => SignalContinuity::Centroid,
                    Some("MS:1000128") => SignalContinuity::Profile,
                    _ => SignalContinuity::Unknown,
                },
                params: row.parameters(),
                precursor: precursors.remove(&key).unwrap_or_default(),
                ..Default::default()
            };
            if wavelength {
                let kind = crate::meta::SpectrumType::ElectromagneticRadiationSpectrum;
                let term = kind.to_param();
                if desc.params.iter().all(|p| p.curie() != term.curie()) {
                    desc.params.push(term.into());
                }
            }
            if let Some(time) = row.float("time") {
                desc.acquisition.scans.push(ScanEvent {
                    start_time: time,
                    ..Default::default()
                });
            }
            if spectra
                .insert(
                    key,
                    SpectrumRow {
                        key,
                        desc,
                        arrays,
                        wavelength,
                    },
                )
                .is_some()
            {
                return Err(invalid("duplicate mzPeak spectrum index"));
            }
        }
        Ok(())
    })?;
    if let Some(table) = archive.table(entity, "scans")? {
        let mut scans = BTreeMap::new();
        table.visit(|batch| {
            let rows = StructArray::from(batch.clone());
            for i in 0..rows.len() {
                let row = Row(&rows, i);
                let mut scan = ScanEvent {
                    start_time: row.float("scan_start_time").unwrap_or_default(),
                    injection_time: row.float("ion_injection_time").unwrap_or_default() as f32,
                    instrument_configuration_id: row
                        .integer("instrument_configuration_id")
                        .and_then(|v| u32::try_from(v).ok())
                        .unwrap_or_default(),
                    spectrum_reference: row.string("spectrum_reference").map(Into::into),
                    params: Some(Box::new(row.parameters())),
                    ..Default::default()
                };
                for (column, term, name) in IMAGE_POSITIONS {
                    if let Some(value) = row.integer(column) {
                        if scan.get_param_by_curie(&term).is_none() {
                            scan.add_param(parameter(
                                name,
                                Some(&term.to_string()),
                                None,
                                Value::Int(value),
                            ));
                        }
                    }
                }
                if let Some(value) = row.float("ion_mobility_value") {
                    scan.add_param(parameter(
                        "ion mobility",
                        row.string("ion_mobility_type"),
                        None,
                        Value::Float(value),
                    ));
                }
                if let Some(windows) = row.list("scan_windows") {
                    if let Some(windows) = windows.as_any().downcast_ref::<StructArray>() {
                        for n in 0..windows.len() {
                            let w = Row(windows, n);
                            if let (Some(lo), Some(hi)) = (
                                w.float("scan_window_lower_limit"),
                                w.float("scan_window_upper_limit"),
                            ) {
                                scan.scan_windows
                                    .push(ScanWindow::new(lo as f32, hi as f32));
                            }
                        }
                    }
                }
                scans.insert((row.index("source_index")?, row.index("scan_index")?), scan);
            }
            Ok(())
        })?;
        let mut last = None;
        for ((source, _), scan) in scans {
            let desc = spectra
                .get_mut(&source)
                .ok_or_else(|| invalid("scan references missing mzPeak spectrum"))?;
            if last != Some(source) {
                desc.desc.acquisition.scans.clear();
            }
            desc.desc.acquisition.scans.push(scan);
            last = Some(source);
        }
    }

    Ok(spectra)
}

/// A reader for mzPeak spectra, with bounded row group caching.
pub struct MzPeakReaderType<C = CentroidPeak, D = DeconvolutedPeak> {
    metadata: FileMetadataConfig,
    spectra: Vec<SpectrumRow>,
    index: OffsetIndex,
    position: usize,
    detail: DetailLevel,
    data: Option<SignalTable>,
    peaks: Option<SignalTable>,
    chromatograms: Vec<(usize, ChromatogramDescription)>,
    chromatogram_data: Option<SignalTable>,
    wavelength_data: Option<SignalTable>,
    chromatogram_auxiliary: BTreeMap<usize, Vec<DataArray>>,
    marker: PhantomData<(C, D)>,
}

pub type MzPeakReader = MzPeakReaderType<CentroidPeak, DeconvolutedPeak>;

impl<C: CentroidLike, D: DeconvolutedCentroidLike> MzPeakReaderType<C, D> {
    pub fn new(path: impl AsRef<Path>) -> io::Result<Self> {
        let path = path.as_ref();
        let archive = Archive::open(path)?;
        let metadata = file_metadata(&archive.metadata);
        let mass_spectra = spectrum_rows(&archive, "spectrum", false)?;
        let wavelength_spectra = spectrum_rows(&archive, "wavelength_spectrum", true)?;
        let mut chromatogram_auxiliary = BTreeMap::new();
        let mut index = OffsetIndex::new("spectrum".into());
        let spectra = mass_spectra
            .into_values()
            .chain(wavelength_spectra.into_values())
            .enumerate()
            .map(|(i, mut row)| {
                row.desc.index = i;
                index.insert(row.desc.id.clone(), i as u64);
                row
            })
            .collect();
        let mut chromatograms = BTreeMap::new();
        let mut precursors = read_precursors(&archive, "chromatogram")?;
        let mut products = read_products(&archive)?;
        if let Some(table) = archive.table("chromatogram", "metadata")? {
            table.visit(|batch| {
                let rows = StructArray::from(batch.clone());
                for i in 0..rows.len() {
                    let row = Row(&rows, i);
                    let key = row.index("index")?;
                    let arrays = read_arrays(row)?;
                    if !arrays.is_empty() {
                        chromatogram_auxiliary.insert(key, arrays);
                    }
                    let desc = ChromatogramDescription {
                        id: row
                            .string("id")
                            .ok_or_else(|| invalid("missing mzPeak chromatogram ID"))?
                            .into(),
                        polarity: polarity(row.integer("scan_polarity")),
                        chromatogram_type: row
                            .string("chromatogram_type")
                            .and_then(|s| s.parse::<CURIE>().ok())
                            .and_then(ChromatogramType::from_curie)
                            .unwrap_or_default(),
                        params: row.parameters(),
                        precursor: precursors.remove(&key).unwrap_or_default(),
                        products: products.remove(&key).unwrap_or_default(),
                        ..Default::default()
                    };
                    chromatograms.insert(key, desc);
                }
                Ok(())
            })?;
        }
        Ok(Self {
            metadata,
            spectra,
            index,
            position: 0,
            detail: DetailLevel::Full,
            data: archive
                .table("spectrum", "data_arrays")?
                .map(|t| SignalTable::new(t, ArrayType::MZArray))
                .transpose()?,
            peaks: archive
                .table("spectrum", "peaks")?
                .map(|t| SignalTable::new(t, ArrayType::MZArray))
                .transpose()?,
            chromatograms: chromatograms
                .into_iter()
                .enumerate()
                .map(|(i, (key, mut desc))| {
                    desc.index = i;
                    (key, desc)
                })
                .collect(),
            chromatogram_data: archive
                .table("chromatogram", "data_arrays")?
                .map(|t| SignalTable::new(t, ArrayType::TimeArray))
                .transpose()?,
            wavelength_data: archive
                .table("wavelength_spectrum", "data_arrays")?
                .map(|t| SignalTable::new(t, ArrayType::WavelengthArray))
                .transpose()?,
            chromatogram_auxiliary,
            marker: PhantomData,
        })
    }

    pub(crate) fn has_point_mobility(&self) -> bool {
        [&self.data, &self.peaks]
            .into_iter()
            .flatten()
            .any(|table| table.mobility.is_some())
    }

    pub fn read_spectrum(&mut self, index: usize) -> io::Result<MultiLayerSpectrum<C, D>> {
        let SpectrumRow {
            key,
            desc,
            arrays: auxiliary,
            wavelength,
        } = self
            .spectra
            .get(index)
            .ok_or_else(|| io::Error::from(io::ErrorKind::NotFound))?;
        let mut spectrum = MultiLayerSpectrum {
            description: desc.clone(),
            ..Default::default()
        };
        if self.detail != DetailLevel::MetadataOnly {
            let axis = if *wavelength {
                ArrayType::WavelengthArray
            } else {
                ArrayType::MZArray
            };
            let mut none = None;
            let (primary, fallback) = if *wavelength {
                (&mut self.wavelength_data, &mut none)
            } else if desc.signal_continuity == SignalContinuity::Centroid {
                (&mut self.peaks, &mut self.data)
            } else {
                (&mut self.data, &mut self.peaks)
            };
            for table in [primary, fallback].into_iter().flatten() {
                if let Some(arrays) = table.arrays(*key, axis.clone())? {
                    spectrum.arrays = Some(arrays);
                    break;
                }
            }
            if spectrum.arrays.is_none() {
                spectrum.arrays = Some(Signal::default().arrays(axis, None)?);
            }
            merge(spectrum.arrays.as_mut().unwrap(), auxiliary)?;
        }
        Ok(spectrum)
    }

    /// Read the separate stored peak list even when the spectrum has profile data.
    pub fn read_peak_arrays(&mut self, index: usize) -> io::Result<Option<BinaryArrayMap>> {
        let row = self
            .spectra
            .get(index)
            .ok_or_else(|| io::Error::from(io::ErrorKind::NotFound))?;
        if row.wavelength {
            return Ok(None);
        }
        self.peaks
            .as_mut()
            .map(|table| table.arrays(row.key, ArrayType::MZArray))
            .transpose()
            .map(Option::flatten)
    }

    fn read_chromatogram(&mut self, index: usize) -> io::Result<Chromatogram> {
        let (key, desc) = self
            .chromatograms
            .get(index)
            .ok_or_else(|| io::Error::from(io::ErrorKind::NotFound))?;
        let arrays = self
            .chromatogram_data
            .as_mut()
            .map(|t| t.arrays(*key, ArrayType::TimeArray))
            .transpose()?
            .flatten();
        let mut arrays = match arrays {
            Some(arrays) => arrays,
            None => Signal::default().arrays(ArrayType::TimeArray, None)?,
        };
        if let Some(auxiliary) = self.chromatogram_auxiliary.get(key) {
            merge(&mut arrays, auxiliary)?;
        }
        Ok(Chromatogram::new(desc.clone(), arrays))
    }
}

impl<C: CentroidLike, D: DeconvolutedCentroidLike> Iterator for MzPeakReaderType<C, D> {
    type Item = MultiLayerSpectrum<C, D>;
    fn next(&mut self) -> Option<Self::Item> {
        let index = self.position;
        if index >= self.spectra.len() {
            return None;
        }
        self.position += 1;
        self.get_spectrum_by_index(index)
    }
}

impl<C: CentroidLike, D: DeconvolutedCentroidLike> SpectrumSource<C, D> for MzPeakReaderType<C, D> {
    fn reset(&mut self) {
        self.position = 0;
    }
    fn detail_level(&self) -> &DetailLevel {
        &self.detail
    }
    fn set_detail_level(&mut self, level: DetailLevel) {
        self.detail = level;
    }
    fn get_spectrum_by_id(&mut self, id: &str) -> Option<MultiLayerSpectrum<C, D>> {
        self.get_spectrum_by_index(self.index.get(id)? as usize)
    }
    fn get_spectrum_by_index(&mut self, index: usize) -> Option<MultiLayerSpectrum<C, D>> {
        if index >= self.spectra.len() {
            return None;
        }
        self.read_spectrum(index)
            .map_err(|error| log::error!("failed reading mzPeak spectrum {index}: {error}"))
            .ok()
    }
    fn get_index(&self) -> &OffsetIndex {
        &self.index
    }
    fn set_index(&mut self, index: OffsetIndex) {
        self.index = index;
    }
}

impl<C: CentroidLike, D: DeconvolutedCentroidLike> RandomAccessSpectrumIterator<C, D>
    for MzPeakReaderType<C, D>
{
    fn start_from_id(&mut self, id: &str) -> Result<&mut Self, SpectrumAccessError> {
        let i = self
            .index
            .get(id)
            .ok_or_else(|| SpectrumAccessError::SpectrumIdNotFound(id.into()))?;
        self.start_from_index(i as usize)
    }
    fn start_from_index(&mut self, index: usize) -> Result<&mut Self, SpectrumAccessError> {
        if index >= self.spectra.len() {
            return Err(SpectrumAccessError::SpectrumIndexNotFound(index));
        }
        self.position = index;
        Ok(self)
    }
    fn start_from_time(&mut self, time: f64) -> Result<&mut Self, SpectrumAccessError> {
        let index = self
            .spectra
            .iter()
            .position(|row| row.desc.acquisition.start_time() >= time)
            .ok_or(SpectrumAccessError::SpectrumNotFound)?;
        self.start_from_index(index)
    }
}

impl<C: CentroidLike, D: DeconvolutedCentroidLike> MSDataFileMetadata for MzPeakReaderType<C, D> {
    crate::delegate_impl_metadata_trait!(metadata);
}

impl<C: CentroidLike, D: DeconvolutedCentroidLike> ChromatogramSource for MzPeakReaderType<C, D> {
    fn get_chromatogram_by_id(&mut self, id: &str) -> Option<Chromatogram> {
        let i = self
            .chromatograms
            .iter()
            .position(|(_, desc)| desc.id == id)?;
        self.get_chromatogram_by_index(i)
    }
    fn get_chromatogram_by_index(&mut self, index: usize) -> Option<Chromatogram> {
        self.read_chromatogram(index)
            .map_err(|error| log::error!("failed reading mzPeak chromatogram {index}: {error}"))
            .ok()
    }
    fn count_chromatograms(&self) -> usize {
        self.chromatograms.len()
    }
}

impl<C: CentroidLike, D: DeconvolutedCentroidLike> MZFileReader<C, D> for MzPeakReaderType<C, D> {
    fn construct_index_from_stream(&mut self) -> u64 {
        self.spectra.len() as u64
    }

    fn open_file(_file: std::fs::File) -> io::Result<Self> {
        Err(io::Error::new(
            io::ErrorKind::Unsupported,
            "open mzPeak archives by path",
        ))
    }

    fn open_path<P: Into<std::path::PathBuf> + Clone>(path: P) -> io::Result<Self> {
        Self::new(path.into())
    }
}
