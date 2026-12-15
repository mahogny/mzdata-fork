use std::fs::File;
use std::io::{self, Read, Write};
use std::path::{Path, PathBuf};
use std::sync::Arc;

use arrow_array::{
    Array, ArrayRef, BooleanArray, Float32Array, Float64Array, Int32Array, Int64Array, Int8Array,
    LargeListArray, RecordBatch, StringArray, StructArray, UInt32Array, UInt64Array, UInt8Array,
};
use arrow_buffer::OffsetBuffer;
use arrow_schema::{DataType, Field, Schema};
use parquet::arrow::ArrowWriter;
use parquet::basic::Compression;
use parquet::file::{metadata::KeyValue, properties::WriterProperties};
use serde_json::{json, Value};
use sha2::{Digest, Sha512};
use zip::{write::SimpleFileOptions, CompressionMethod, ZipWriter};

use crate::io::traits::SpectrumWriter;
use crate::meta::{FileMetadataConfig, MSDataFileMetadata};
use crate::params::{Param, Unit, Value as ParamValue};
use crate::prelude::*;
use crate::spectrum::{
    ArrayType, BinaryArrayMap, Chromatogram, ChromatogramDescription, ChromatogramLike,
    IonMobilityMeasure, IsolationWindow, Precursor, RefPeakDataLevel, SignalContinuity,
    SpectrumDescription,
};

use super::{
    auxiliary::{collect_arrays, AuxiliaryArray},
    invalid,
    metadata::{encode_file_metadata, polarity_code, IMAGE_POSITIONS},
    INDEX,
};

type Columns = Vec<(&'static str, ArrayRef)>;

macro_rules! col {
    ($name:literal, $ty:ty, $values:expr) => {
        ($name, Arc::new(<$ty>::from_iter($values)) as ArrayRef)
    };
}

fn structure(columns: Columns) -> StructArray {
    let cols: Vec<_> = columns
        .into_iter()
        .map(|(name, array)| {
            (
                Arc::new(Field::new(name, array.data_type().clone(), true)),
                array,
            )
        })
        .collect();
    StructArray::from(cols)
}

fn batch(columns: Columns) -> RecordBatch {
    RecordBatch::from(structure(columns))
}

fn list(lengths: Vec<usize>, values: StructArray) -> ArrayRef {
    let offsets = OffsetBuffer::<i64>::from_lengths(lengths);
    let value = Arc::new(Field::new("item", values.data_type().clone(), true));
    Arc::new(LargeListArray::new(value, offsets, Arc::new(values), None))
}

fn parameters<'a>(rows: impl Iterator<Item = &'a [Param]>) -> ArrayRef {
    let rows: Vec<_> = rows.collect();
    let params: Vec<_> = rows.iter().flat_map(|p| p.iter()).collect();
    list(
        rows.iter().map(|p| p.len()).collect(),
        parameter_struct(&params),
    )
}

fn parameter_struct(params: &[&Param]) -> StructArray {
    let values = structure(vec![
        col!(
            "integer",
            Int64Array,
            params.iter().map(|p| match p.value {
                ParamValue::Int(v) => Some(v),
                _ => None,
            })
        ),
        col!(
            "float",
            Float64Array,
            params.iter().map(|p| match p.value {
                ParamValue::Float(v) => Some(v),
                _ => None,
            })
        ),
        col!(
            "string",
            StringArray,
            params.iter().map(|p| match &p.value {
                ParamValue::Int(_)
                | ParamValue::Float(_)
                | ParamValue::Boolean(_)
                | ParamValue::Empty => None,
                value => Some(value.to_string()),
            })
        ),
        col!(
            "boolean",
            BooleanArray,
            params.iter().map(|p| match p.value {
                ParamValue::Boolean(v) => Some(v),
                _ => None,
            })
        ),
    ]);
    structure(vec![
        ("value", Arc::new(values)),
        col!(
            "accession",
            StringArray,
            params.iter().map(|p| p.curie().map(|v| v.to_string()))
        ),
        col!(
            "name",
            StringArray,
            params.iter().map(|p| Some(p.name.as_str()))
        ),
        col!(
            "unit",
            StringArray,
            params
                .iter()
                .map(|p| p.unit.to_curie().map(|v| v.to_string()))
        ),
    ])
}

fn auxiliary_arrays<'a>(rows: impl Iterator<Item = &'a [AuxiliaryArray]>) -> ArrayRef {
    let rows: Vec<_> = rows.collect();
    let arrays: Vec<_> = rows.iter().flat_map(|row| row.iter()).collect();
    let values = UInt8Array::from_iter_values(arrays.iter().flat_map(|a| a.data.iter().copied()));
    let data = LargeListArray::new(
        Arc::new(Field::new("item", DataType::UInt8, false)),
        OffsetBuffer::from_lengths(arrays.iter().map(|a| a.data.len())),
        Arc::new(values),
        None,
    );
    let names = parameter_struct(&arrays.iter().map(|a| &a.name).collect::<Vec<_>>());
    let columns = structure(vec![
        ("data", Arc::new(data)),
        ("name", Arc::new(names)),
        col!(
            "data_type",
            StringArray,
            arrays.iter().map(|a| Some(a.dtype.as_str()))
        ),
        col!(
            "compression",
            StringArray,
            arrays.iter().map(|a| Some(a.compression))
        ),
        col!("items", UInt64Array, arrays.iter().map(|a| Some(a.count))),
        col!(
            "unit",
            StringArray,
            arrays.iter().map(|a| a.unit.as_deref())
        ),
        (
            "parameters",
            parameters(arrays.iter().map(|a| a.parameters.as_slice())),
        ),
        col!(
            "data_processing_id",
            StringArray,
            arrays.iter().map(|a| a.processing.as_deref())
        ),
    ]);
    list(rows.iter().map(|row| row.len()).collect(), columns)
}

type DataRow<T> = (T, u64, Vec<AuxiliaryArray>);

struct SpectrumRow {
    description: SpectrumDescription,
    data_count: u64,
    peak_count: u64,
    auxiliary: Vec<AuxiliaryArray>,
}

fn properties(metadata: Vec<KeyValue>) -> WriterProperties {
    WriterProperties::builder()
        .set_compression(Compression::ZSTD(Default::default()))
        .set_max_row_group_row_count(Some(128 * 1024))
        .set_key_value_metadata(Some(metadata))
        .build()
}

struct Entry {
    name: &'static str,
    entity: &'static str,
    facet: &'static str,
}

const PROFILE: Entry = Entry {
    name: "spectra_data.parquet",
    entity: "spectrum",
    facet: "data_arrays",
};
const PEAKS: Entry = Entry {
    name: "spectra_peaks.parquet",
    entity: "spectrum",
    facet: "peaks",
};
const WAVELENGTH: Entry = Entry {
    name: "wavelength_spectra_data.parquet",
    entity: "wavelength_spectrum",
    facet: "data_arrays",
};
const CHROM: Entry = Entry {
    name: "chromatograms_data.parquet",
    entity: "chromatogram",
    facet: "data_arrays",
};

type Mobility = (&'static str, &'static str, &'static str, ArrayType);

fn mobility_array(arrays: &BinaryArrayMap) -> Option<Mobility> {
    [
        (
            "mean_inverse_reduced_ion_mobility",
            "MS:1003006",
            "MS:1002814",
            ArrayType::MeanInverseReducedIonMobilityArray,
        ),
        (
            "raw_inverse_reduced_ion_mobility",
            "MS:1003008",
            "MS:1002814",
            ArrayType::RawInverseReducedIonMobilityArray,
        ),
        (
            "mean_drift_time",
            "MS:1002477",
            "UO:0000028",
            ArrayType::MeanDriftTimeArray,
        ),
        (
            "raw_drift_time",
            "MS:1003153",
            "UO:0000028",
            ArrayType::RawDriftTimeArray,
        ),
    ]
    .into_iter()
    .find(|(_, _, _, kind)| arrays.has_array(kind))
}

fn intensity_unit(arrays: &BinaryArrayMap) -> Unit {
    arrays
        .get(&ArrayType::IntensityArray)
        .map_or(Unit::Unknown, |array| array.unit)
}

/// Layout for the signal tables in an mzPeak archive.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum MzPeakLayout {
    #[default]
    Point,
    /// Store sorted signals as bounded chunks with lossless coordinates.
    Chunk,
}

fn list_type(item: DataType) -> DataType {
    DataType::LargeList(Arc::new(Field::new("item", item, true)))
}

fn chunk_values(values: ArrayRef) -> ArrayRef {
    let offsets = OffsetBuffer::from_lengths([values.len()]);
    let field = Arc::new(Field::new("item", values.data_type().clone(), true));
    Arc::new(LargeListArray::new(field, offsets, values, None))
}

fn chunk_secondary(values: ArrayRef) -> ArrayRef {
    if values.null_count() == values.len() {
        arrow_array::new_null_array(&list_type(values.data_type().clone()), 1)
    } else {
        chunk_values(values)
    }
}

struct SignalWriter {
    writer: ArrowWriter<File>,
    schema: Arc<Schema>,
    mobility: Option<Mobility>,
    absorbance_column: bool,
    charge_column: bool,
    layout: MzPeakLayout,
}

impl SignalWriter {
    fn new(
        dir: &Path,
        entry: &Entry,
        mobility: Option<Mobility>,
        layout: MzPeakLayout,
    ) -> io::Result<Self> {
        let kind = entry.entity;
        let (index, coordinate, accession, name, unit) = if kind == "spectrum" {
            (
                "spectrum_index",
                "mz",
                "MS:1000514",
                "m/z array",
                "MS:1000040",
            )
        } else if kind == WAVELENGTH.entity {
            (
                "wavelength_spectrum_index",
                "wavelength",
                "MS:1000617",
                "wavelength array",
                "UO:0000018",
            )
        } else {
            (
                "chromatogram_index",
                "time",
                "MS:1000595",
                "time array",
                "UO:0000031",
            )
        };
        let chunked = layout == MzPeakLayout::Chunk;
        let prefix = if chunked { "chunk" } else { "point" };
        let secondary = if chunked { "chunk_secondary" } else { "point" };
        let mut fields = Vec::new();
        let mut descriptors = Vec::new();
        let mut add = |column: &str,
                       ty,
                       accession: &str,
                       name: &str,
                       dtype: &str,
                       unit,
                       rank,
                       buffer| {
            let mut props = [
                ("context", kind),
                ("array_accession", accession),
                ("array_name", name),
                ("data_type_accession", dtype),
                ("buffer_format", buffer),
                ("buffer_priority", "primary"),
            ]
            .into_iter()
            .map(|(k, v)| (k.into(), v.into()))
            .collect::<std::collections::HashMap<String, String>>();
            if let Some(unit) = unit {
                props.insert("unit".into(), String::from(unit));
            }
            if let Some(rank) = rank {
                props.insert("sorting_rank".into(), format!("{rank}"));
            }
            fields.push(Field::new(column, ty, rank != Some(0)).with_metadata(props));
            descriptors.push(json!({
                "context": kind, "path": format!("{prefix}.{column}"), "data_type": dtype,
                "array_type": accession, "array_name": name, "unit": unit, "buffer_format": buffer,
                "buffer_priority": "primary", "sorting_rank": rank, "data_processing_id": null, "transform": null,
            }));
        };
        add(
            index,
            DataType::UInt64,
            "MS:1003870",
            "index array",
            "MS:1000522",
            None,
            Some(0),
            "index",
        );
        if chunked {
            for (suffix, dtype, buffer) in [
                ("chunk_start", DataType::Float64, "chunk_start"),
                ("chunk_end", DataType::Float64, "chunk_end"),
                ("chunk_values", list_type(DataType::Float64), "chunk_values"),
            ] {
                add(
                    &format!("{coordinate}_{suffix}"),
                    dtype,
                    accession,
                    name,
                    "MS:1000523",
                    Some(unit),
                    Some(1),
                    buffer,
                );
            }
            add(
                "chunk_encoding",
                DataType::Utf8,
                accession,
                name,
                "MS:1000523",
                Some(unit),
                Some(1),
                "chunk_encoding",
            );
        } else {
            add(
                coordinate,
                DataType::Float64,
                accession,
                name,
                "MS:1000523",
                Some(unit),
                Some(1),
                "point",
            );
        }
        let signal_type = |ty: DataType| if chunked { list_type(ty) } else { ty };
        add(
            "intensity",
            signal_type(DataType::Float32),
            "MS:1000515",
            "intensity array",
            "MS:1000521",
            Some("MS:1000131"),
            None,
            secondary,
        );
        let absorbance_column = kind == CHROM.entity || kind == WAVELENGTH.entity;
        if absorbance_column {
            add(
                "intensity_f32_au",
                signal_type(DataType::Float32),
                "MS:1000515",
                "intensity array",
                "MS:1000521",
                Some("UO:0000269"),
                None,
                secondary,
            );
        }
        if let Some((column, accession, unit, _)) = mobility {
            add(
                column,
                signal_type(DataType::Float64),
                accession,
                &column.replace('_', " "),
                "MS:1000523",
                Some(unit),
                None,
                secondary,
            );
        }
        let charge_column = entry.facet == PEAKS.facet;
        if charge_column {
            add(
                "charge",
                signal_type(DataType::Int32),
                "MS:1000516",
                "charge array",
                "MS:1000519",
                None,
                None,
                secondary,
            );
        }
        let schema = Arc::new(Schema::new(vec![Field::new(
            prefix,
            DataType::Struct(fields.into()),
            false,
        )]));
        let metadata = vec![KeyValue::new(
            format!("{kind}_array_index"),
            Some(
                json!({
                    "prefix": prefix, "entries": descriptors,
                })
                .to_string(),
            ),
        )];
        let writer = ArrowWriter::try_new(
            File::create(dir.join(entry.name))?,
            schema.clone(),
            Some(properties(metadata)),
        )
        .map_err(invalid)?;
        Ok(Self {
            writer,
            schema,
            mobility,
            absorbance_column,
            charge_column,
            layout,
        })
    }

    fn write(
        &mut self,
        index: u64,
        x: &[f64],
        y: &[f32],
        intensity_unit: Unit,
        mobility: Option<&[f64]>,
        charge: Option<&[i32]>,
    ) -> io::Result<()> {
        if x.len() != y.len()
            || mobility.is_some_and(|im| im.len() != x.len())
            || charge.is_some_and(|z| !self.charge_column || z.len() != x.len())
        {
            return Err(invalid("mismatched mzPeak signal array lengths"));
        }
        if x.is_empty() {
            return Ok(());
        }
        if self.layout == MzPeakLayout::Point {
            let ids = UInt64Array::from_iter_values(std::iter::repeat_n(index, x.len()));
            let mut columns: Vec<ArrayRef> =
                vec![Arc::new(ids), Arc::new(Float64Array::from(x.to_vec()))];
            columns.extend(self.secondary(y, intensity_unit, mobility, charge));
            return self.write_batch(columns);
        }

        if x.iter().any(|value| !value.is_finite()) || x.windows(2).any(|p| p[0] > p[1]) {
            return Err(invalid(
                "mzPeak chunks require finite, ascending coordinates",
            ));
        }
        // Keep equal coordinates in one chunk so adjacent chunk bounds cannot overlap.
        let mut start = 0;
        while start < x.len() {
            let mut end = (start + 1024).min(x.len());
            while end < x.len() && x[end - 1] == x[end] {
                end += 1;
            }
            let mut columns: Vec<ArrayRef> = vec![
                Arc::new(UInt64Array::from(vec![index])),
                Arc::new(Float64Array::from(vec![x[start]])),
                Arc::new(Float64Array::from(vec![x[end - 1]])),
                chunk_values(Arc::new(Float64Array::from(x[start + 1..end].to_vec()))),
                Arc::new(StringArray::from(vec!["MS:1000576"])),
            ];
            columns.extend(
                self.secondary(
                    &y[start..end],
                    intensity_unit,
                    mobility.map(|values| &values[start..end]),
                    charge.map(|values| &values[start..end]),
                )
                .into_iter()
                .map(chunk_secondary),
            );
            self.write_batch(columns)?;
            start = end;
        }
        Ok(())
    }

    fn secondary(
        &self,
        y: &[f32],
        unit: Unit,
        mobility: Option<&[f64]>,
        charge: Option<&[i32]>,
    ) -> Vec<ArrayRef> {
        let values = Float32Array::from(y.to_vec());
        let mut columns: Vec<ArrayRef> = if self.absorbance_column {
            let nulls = Float32Array::new_null(y.len());
            if unit == Unit::AbsorbanceUnit {
                vec![Arc::new(nulls), Arc::new(values)]
            } else {
                vec![Arc::new(values), Arc::new(nulls)]
            }
        } else {
            vec![Arc::new(values)]
        };
        if self.mobility.is_some() {
            let values = mobility.map_or_else(
                || Float64Array::new_null(y.len()),
                |im| Float64Array::from(im.to_vec()),
            );
            columns.push(Arc::new(values));
        }
        if self.charge_column {
            let values = charge.map_or_else(
                || Int32Array::new_null(y.len()),
                |z| Int32Array::from(z.to_vec()),
            );
            columns.push(Arc::new(values));
        }
        columns
    }

    fn write_batch(&mut self, columns: Vec<ArrayRef>) -> io::Result<()> {
        let DataType::Struct(fields) = self.schema.field(0).data_type() else {
            unreachable!()
        };
        let data = StructArray::try_new(fields.clone(), columns, None).map_err(invalid)?;
        self.writer
            .write(
                &RecordBatch::try_new(self.schema.clone(), vec![Arc::new(data)])
                    .map_err(invalid)?,
            )
            .map_err(invalid)
    }
}

/// A streaming mzPeak writer for point and chunk layouts. Call [`finish`](Self::finish) to publish the archive.
pub struct MzPeakWriter {
    path: PathBuf,
    work: tempfile::TempDir,
    metadata: FileMetadataConfig,
    layout: MzPeakLayout,
    profile: Option<SignalWriter>,
    peaks: Option<SignalWriter>,
    chrom: Option<SignalWriter>,
    wavelength: Option<SignalWriter>,
    spectra: Vec<SpectrumRow>,
    wavelength_spectra: Vec<SpectrumRow>,
    chromatograms: Vec<DataRow<ChromatogramDescription>>,
    state: WriterState,
}

#[derive(PartialEq)]
enum WriterState {
    Open,
    Failed,
    Finished,
}

impl MzPeakWriter {
    pub fn new(path: impl AsRef<Path>) -> io::Result<Self> {
        Self::with_layout(path, MzPeakLayout::Point)
    }

    /// Create a writer using the selected signal layout.
    pub fn with_layout(path: impl AsRef<Path>, layout: MzPeakLayout) -> io::Result<Self> {
        let path = path.as_ref().to_owned();
        let work = tempfile::tempdir_in(parent(&path))?;
        Ok(Self {
            path,
            work,
            metadata: FileMetadataConfig::default(),
            layout,
            profile: None,
            peaks: None,
            chrom: None,
            wavelength: None,
            spectra: Vec::new(),
            wavelength_spectra: Vec::new(),
            chromatograms: Vec::new(),
            state: WriterState::Open,
        })
    }

    fn ensure_open(&self) -> io::Result<()> {
        if self.state != WriterState::Open {
            return Err(io::Error::new(
                io::ErrorKind::BrokenPipe,
                "mzPeak writer is closed or failed",
            ));
        }
        Ok(())
    }

    pub fn write_spectrum<C: CentroidLike, D: DeconvolutedCentroidLike>(
        &mut self,
        spectrum: &impl SpectrumLike<C, D>,
    ) -> io::Result<usize> {
        self.ensure_open()?;
        let result = self.add_spectrum(spectrum);
        if result.is_err() {
            self.state = WriterState::Failed;
        }
        result
    }

    fn add_spectrum<C: CentroidLike, D: DeconvolutedCentroidLike>(
        &mut self,
        spectrum: &impl SpectrumLike<C, D>,
    ) -> io::Result<usize> {
        let mut desc = spectrum.description().clone();
        let index = self.spectra.len() as u64;
        let arrays = spectrum.raw_arrays();
        if let Some((arrays, wavelength)) =
            arrays.and_then(|arrays| arrays.get(&ArrayType::WavelengthArray).map(|w| (arrays, w)))
        {
            let x = wavelength.to_f64().map_err(invalid)?;
            let y = arrays.intensities().map_err(invalid)?;
            let auxiliary = collect_arrays(arrays, ArrayType::WavelengthArray, None)?;
            if self.wavelength.is_none() {
                self.wavelength = Some(SignalWriter::new(
                    self.work.path(),
                    &WAVELENGTH,
                    None,
                    self.layout,
                )?);
            }
            let index = self.wavelength_spectra.len() as u64;
            self.wavelength.as_mut().unwrap().write(
                index,
                &x,
                &y,
                intensity_unit(arrays),
                None,
                None,
            )?;
            self.wavelength_spectra.push(SpectrumRow {
                description: desc,
                data_count: x.len() as u64,
                peak_count: 0,
                auxiliary,
            });
            return Ok(x.len());
        }

        let mut peak_count = 0;
        match spectrum.peaks() {
            RefPeakDataLevel::Centroid(peaks) if arrays.is_none() => {
                let (x, y): (Vec<_>, Vec<_>) = peaks
                    .iter()
                    .map(|p| (p.coordinate(), p.intensity()))
                    .unzip();
                peak_count = self.write_points(index, true, &x, &y, None, None, None)?;
                desc.signal_continuity = SignalContinuity::Centroid;
            }
            RefPeakDataLevel::Deconvoluted(peaks) => {
                let mut points = Vec::with_capacity(peaks.len());
                for peak in peaks.iter() {
                    let peak = peak.as_centroid();
                    if peak.charge == 0 || !peak.neutral_mass.is_finite() {
                        return Err(invalid("invalid mzPeak deconvoluted peak"));
                    }
                    points.push((peak.mz(), peak.intensity, peak.charge));
                }
                points.sort_by(|a, b| a.0.total_cmp(&b.0));
                let mut x = Vec::with_capacity(points.len());
                let mut y = Vec::with_capacity(points.len());
                let mut charge = Vec::with_capacity(points.len());
                for (mz, intensity, z) in points {
                    x.push(mz);
                    y.push(intensity);
                    charge.push(z);
                }
                peak_count = self.write_points(index, true, &x, &y, None, None, Some(&charge))?;
                if arrays.is_none() {
                    desc.signal_continuity = SignalContinuity::Centroid;
                }
            }
            _ => {}
        }
        let raw_is_peaks = peak_count == 0 && desc.signal_continuity == SignalContinuity::Centroid;
        let (count, auxiliary) = if let Some(arrays) = arrays {
            let mobility = mobility_array(arrays);
            let auxiliary =
                collect_arrays(arrays, ArrayType::MZArray, mobility.as_ref().map(|v| &v.3))?;
            let count = if arrays.has_array(&ArrayType::MZArray)
                || arrays.has_array(&ArrayType::IntensityArray)
            {
                let x = arrays.mzs().map_err(invalid)?;
                let y = arrays.intensities().map_err(invalid)?;
                let values = mobility
                    .as_ref()
                    .and_then(|v| arrays.get(&v.3))
                    .map(|a| a.to_f64())
                    .transpose()
                    .map_err(invalid)?;
                self.write_points(
                    index,
                    raw_is_peaks,
                    &x,
                    &y,
                    mobility,
                    values.as_deref(),
                    None,
                )?
            } else {
                0
            };
            (count, auxiliary)
        } else {
            (0, Vec::new())
        };
        let (data_count, peak_count) = if raw_is_peaks {
            (0, count)
        } else {
            (count, peak_count)
        };
        self.spectra.push(SpectrumRow {
            description: desc,
            data_count: data_count as u64,
            peak_count: peak_count as u64,
            auxiliary,
        });
        Ok(data_count + peak_count)
    }

    fn write_points(
        &mut self,
        index: u64,
        centroid: bool,
        x: &[f64],
        y: &[f32],
        mobility: Option<Mobility>,
        values: Option<&[f64]>,
        charge: Option<&[i32]>,
    ) -> io::Result<usize> {
        let (slot, entry) = if centroid {
            (&mut self.peaks, &PEAKS)
        } else {
            (&mut self.profile, &PROFILE)
        };
        if slot.is_none() {
            *slot = Some(SignalWriter::new(
                self.work.path(),
                entry,
                mobility.clone(),
                self.layout,
            )?);
        }
        let writer = slot.as_mut().unwrap();
        if mobility.is_some() && mobility != writer.mobility {
            return Err(io::Error::new(
                io::ErrorKind::Unsupported,
                "mzPeak signal mobility axis changes within a table",
            ));
        }
        writer.write(index, x, y, Unit::DetectorCounts, values, charge)?;
        Ok(x.len())
    }

    pub fn write_chromatogram(&mut self, chromatogram: &Chromatogram) -> io::Result<()> {
        self.ensure_open()?;
        let result = self.add_chromatogram(chromatogram);
        if result.is_err() {
            self.state = WriterState::Failed;
        }
        result
    }

    fn add_chromatogram(&mut self, chromatogram: &Chromatogram) -> io::Result<()> {
        let x = chromatogram.time().map_err(invalid)?;
        let y = chromatogram.intensity().map_err(invalid)?;
        if self.chrom.is_none() {
            self.chrom = Some(SignalWriter::new(
                self.work.path(),
                &CHROM,
                None,
                self.layout,
            )?);
        }
        self.chrom.as_mut().unwrap().write(
            self.chromatograms.len() as u64,
            &x,
            &y,
            intensity_unit(&chromatogram.arrays),
            None,
            None,
        )?;
        let auxiliary = collect_arrays(&chromatogram.arrays, ArrayType::TimeArray, None)?;
        self.chromatograms.push((
            chromatogram.description().clone(),
            x.len() as u64,
            auxiliary,
        ));
        Ok(())
    }

    pub fn finish(&mut self) -> io::Result<()> {
        if self.state == WriterState::Finished {
            return Ok(());
        }
        self.ensure_open()?;
        self.state = WriterState::Failed;
        self.publish()?;
        self.state = WriterState::Finished;
        Ok(())
    }

    fn publish(&mut self) -> io::Result<()> {
        let dir = self.work.path();
        let mut files = Vec::new();
        let profile = match self.profile.take() {
            Some(writer) => writer,
            None => SignalWriter::new(dir, &PROFILE, None, self.layout)?,
        };
        profile.writer.close().map_err(invalid)?;
        files.push(PROFILE);
        for (writer, entry) in [
            (self.peaks.take(), PEAKS),
            (self.chrom.take(), CHROM),
            (self.wavelength.take(), WAVELENGTH),
        ] {
            if let Some(writer) = writer {
                writer.writer.close().map_err(invalid)?;
                files.push(entry);
            }
        }
        write_spectra(dir, &mut files, &self.spectra, false)?;
        if !self.wavelength_spectra.is_empty() {
            write_spectra(dir, &mut files, &self.wavelength_spectra, true)?;
        }
        write_chromatograms(dir, &mut files, &self.chromatograms)?;
        let mut output = tempfile::NamedTempFile::new_in(parent(&self.path))?;
        let mut zip = ZipWriter::new(output.as_file_mut());
        let mut entries = Vec::new();
        for entry in files {
            let mut source = File::open(dir.join(entry.name))?;
            let options = SimpleFileOptions::default()
                .compression_method(CompressionMethod::Stored)
                .large_file(source.metadata()?.len() >= u32::MAX as u64);
            zip.start_file(entry.name, options).map_err(invalid)?;
            let mut digest = Sha512::new();
            let mut buffer = vec![0; 128 * 1024];
            loop {
                let read = source.read(&mut buffer)?;
                if read == 0 {
                    break;
                }
                digest.update(&buffer[..read]);
                zip.write_all(&buffer[..read])?;
            }
            entries.push(json!({"name": entry.name, "entity_type": entry.entity, "data_kind": entry.facet,
                "checksum": hex::encode(digest.finalize()), "column_mapping": column_mapping(entry.entity, entry.facet), "parameters": []}));
        }
        zip.start_file(
            INDEX,
            SimpleFileOptions::default().compression_method(CompressionMethod::Stored),
        )
        .map_err(invalid)?;
        serde_json::to_writer(
            &mut zip,
            &json!({"files": entries, "metadata": encode_file_metadata(&self.metadata)}),
        )
        .map_err(invalid)?;
        zip.finish().map_err(invalid)?;
        output.persist(&self.path).map_err(|e| e.error)?;
        Ok(())
    }
}

fn parent(path: &Path) -> &Path {
    path.parent()
        .filter(|p| !p.as_os_str().is_empty())
        .unwrap_or(Path::new("."))
}

impl MSDataFileMetadata for MzPeakWriter {
    crate::delegate_impl_metadata_trait!(metadata);
}

impl<C: CentroidLike, D: DeconvolutedCentroidLike> SpectrumWriter<C, D> for MzPeakWriter {
    fn write<S: SpectrumLike<C, D> + 'static>(&mut self, spectrum: &S) -> io::Result<usize> {
        self.write_spectrum(spectrum)
    }
    fn flush(&mut self) -> io::Result<()> {
        self.ensure_open()?;
        for writer in [
            &mut self.profile,
            &mut self.peaks,
            &mut self.chrom,
            &mut self.wavelength,
        ]
        .into_iter()
        .flatten()
        {
            if let Err(error) = writer.writer.flush() {
                self.state = WriterState::Failed;
                return Err(invalid(error));
            }
        }
        Ok(())
    }
    fn close(&mut self) -> io::Result<()> {
        self.finish()
    }
}

fn write_table(
    dir: &Path,
    files: &mut Vec<Entry>,
    entry: Entry,
    batch: RecordBatch,
) -> io::Result<()> {
    let count = KeyValue::new(
        format!("{}_count", entry.entity),
        Some(batch.num_rows().to_string()),
    );
    let mut writer = ArrowWriter::try_new(
        File::create(dir.join(entry.name))?,
        batch.schema(),
        Some(properties(vec![count])),
    )
    .map_err(invalid)?;
    writer.write(&batch).map_err(invalid)?;
    writer.close().map_err(invalid)?;
    files.push(entry);
    Ok(())
}

fn write_spectra(
    dir: &Path,
    files: &mut Vec<Entry>,
    spectra: &[SpectrumRow],
    wavelength: bool,
) -> io::Result<()> {
    let rows = spectra.iter().map(|row| &row.description);
    let (entity, metadata_file, scans_file) = if wavelength {
        (
            WAVELENGTH.entity,
            "wavelength_spectra_metadata.parquet",
            "wavelength_spectra_metadata_scans.parquet",
        )
    } else {
        (
            PROFILE.entity,
            "spectra_metadata.parquet",
            "spectra_metadata_scans.parquet",
        )
    };
    let mut columns = vec![
        (
            "auxiliary_arrays",
            auxiliary_arrays(spectra.iter().map(|row| row.auxiliary.as_slice())),
        ),
        (
            "parameters",
            parameters(rows.clone().map(|s| s.params.as_slice())),
        ),
        col!(
            "number_of_auxiliary_arrays",
            UInt32Array,
            spectra.iter().map(|row| Some(row.auxiliary.len() as u32))
        ),
        col!("index", UInt64Array, (0..spectra.len() as u64).map(Some)),
        col!("id", StringArray, rows.clone().map(|s| Some(s.id.as_str()))),
        col!(
            "time",
            Float64Array,
            rows.clone()
                .map(|s| s.acquisition.scans.first().map(|scan| scan.start_time))
        ),
        col!(
            "spectrum_representation",
            StringArray,
            rows.clone().map(|s| match s.signal_continuity {
                SignalContinuity::Centroid => Some("MS:1000127"),
                SignalContinuity::Profile => Some("MS:1000128"),
                _ => None,
            })
        ),
        col!(
            "number_of_data_points",
            UInt64Array,
            spectra.iter().map(|row| Some(row.data_count))
        ),
        col!(
            "spectrum_type",
            StringArray,
            rows.clone().map(|s| Some(if wavelength {
                "MS:1000804"
            } else if s.ms_level == 1 {
                "MS:1000579"
            } else {
                "MS:1000580"
            }))
        ),
    ];
    if !wavelength {
        columns.extend([
            col!(
                "ms_level",
                UInt8Array,
                rows.clone().map(|s| Some(s.ms_level))
            ),
            col!(
                "scan_polarity",
                Int8Array,
                rows.clone().map(|s| Some(polarity_code(s.polarity)))
            ),
            col!(
                "number_of_peaks",
                UInt64Array,
                spectra.iter().map(|row| Some(row.peak_count))
            ),
        ]);
    }
    write_table(
        dir,
        files,
        Entry {
            name: metadata_file,
            entity,
            facet: "metadata",
        },
        batch(columns),
    )?;
    let scans: Vec<_> = rows
        .clone()
        .enumerate()
        .flat_map(|(i, s)| {
            s.acquisition
                .scans
                .iter()
                .enumerate()
                .map(move |(j, scan)| (i as u64, j as u64, scan))
        })
        .collect();
    let windows: Vec<_> = scans
        .iter()
        .flat_map(|(_, _, scan)| scan.scan_windows.iter())
        .collect();
    let window_values = structure(vec![
        col!(
            "scan_window_lower_limit",
            Float32Array,
            windows.iter().map(|w| Some(w.lower_bound))
        ),
        col!(
            "scan_window_upper_limit",
            Float32Array,
            windows.iter().map(|w| Some(w.upper_bound))
        ),
        ("parameters", parameters(windows.iter().map(|_| &[][..]))),
    ]);
    let window_values = list(
        scans.iter().map(|s| s.2.scan_windows.len()).collect(),
        window_values,
    );
    let mut scan_columns = vec![
        (
            "parameters",
            parameters(
                scans
                    .iter()
                    .map(|s| s.2.params.as_deref().map(Vec::as_slice).unwrap_or_default()),
            ),
        ),
        ("scan_windows", window_values),
        col!("source_index", UInt64Array, scans.iter().map(|s| Some(s.0))),
        col!("scan_index", UInt64Array, scans.iter().map(|s| Some(s.1))),
        col!(
            "scan_start_time",
            Float64Array,
            scans.iter().map(|s| Some(s.2.start_time))
        ),
        col!(
            "ion_injection_time",
            Float32Array,
            scans.iter().map(|s| Some(s.2.injection_time))
        ),
        col!(
            "instrument_configuration_id",
            UInt32Array,
            scans.iter().map(|s| Some(s.2.instrument_configuration_id))
        ),
        col!(
            "spectrum_reference",
            StringArray,
            scans.iter().map(|s| s.2.spectrum_reference.as_deref())
        ),
        col!(
            "ion_mobility_value",
            Float64Array,
            scans.iter().map(|s| s.2.ion_mobility())
        ),
        col!(
            "ion_mobility_type",
            StringArray,
            scans.iter().map(|s| s
                .2
                .ion_mobility_type()
                .and_then(|p| p.curie())
                .map(|v| v.to_string()))
        ),
    ];
    for (column, term, _) in IMAGE_POSITIONS {
        let values = Int64Array::from_iter(scans.iter().map(|(_, _, scan)| {
            scan.get_param_by_curie(&term)
                .and_then(|param| param.value.to_i64().ok())
        }));
        if values.null_count() < values.len() {
            scan_columns.push((column, Arc::new(values)));
        }
    }
    write_table(
        dir,
        files,
        Entry {
            name: scans_file,
            entity,
            facet: "scans",
        },
        batch(scan_columns),
    )?;
    if !wavelength {
        write_precursors(dir, files, entity, rows.map(|s| s.precursor.as_slice()))?;
    }
    Ok(())
}

fn write_chromatograms(
    dir: &Path,
    files: &mut Vec<Entry>,
    chrom: &[DataRow<ChromatogramDescription>],
) -> io::Result<()> {
    if chrom.is_empty() {
        return Ok(());
    }
    let table = batch(vec![
        (
            "auxiliary_arrays",
            auxiliary_arrays(chrom.iter().map(|(_, _, a)| a.as_slice())),
        ),
        col!(
            "number_of_auxiliary_arrays",
            UInt32Array,
            chrom.iter().map(|(_, _, a)| Some(a.len() as u32))
        ),
        (
            "parameters",
            parameters(chrom.iter().map(|(d, _, _)| d.params.as_slice())),
        ),
        col!("index", UInt64Array, (0..chrom.len() as u64).map(Some)),
        col!(
            "id",
            StringArray,
            chrom.iter().map(|(d, _, _)| Some(d.id.as_str()))
        ),
        col!(
            "scan_polarity",
            Int8Array,
            chrom
                .iter()
                .map(|(d, _, _)| Some(polarity_code(d.polarity)))
        ),
        col!(
            "chromatogram_type",
            StringArray,
            chrom
                .iter()
                .map(|(d, _, _)| Some(d.chromatogram_type.to_curie().to_string()))
        ),
        col!(
            "number_of_data_points",
            UInt64Array,
            chrom.iter().map(|(_, n, _)| Some(*n))
        ),
    ]);
    write_table(
        dir,
        files,
        Entry {
            name: "chromatograms_metadata.parquet",
            entity: "chromatogram",
            facet: "metadata",
        },
        table,
    )?;
    write_precursors(
        dir,
        files,
        "chromatogram",
        chrom.iter().map(|(d, _, _)| d.precursor.as_slice()),
    )?;
    let products: Vec<_> = chrom
        .iter()
        .enumerate()
        .flat_map(|(source, (d, _, _))| {
            d.products
                .iter()
                .enumerate()
                .map(move |(n, p)| (source as u64, n as u64, &p.isolation_window))
        })
        .collect();
    if products.is_empty() {
        return Ok(());
    }
    let table = batch(vec![
        col!(
            "source_index",
            UInt64Array,
            products.iter().map(|p| Some(p.0))
        ),
        col!(
            "product_index",
            UInt64Array,
            products.iter().map(|p| Some(p.1))
        ),
        (
            "isolation_window",
            Arc::new(windows(products.iter().map(|p| p.2))),
        ),
    ]);
    write_table(
        dir,
        files,
        Entry {
            name: "chromatograms_metadata_products.parquet",
            entity: "chromatogram",
            facet: "products",
        },
        table,
    )?;
    Ok(())
}

fn windows<'a>(rows: impl Iterator<Item = &'a IsolationWindow> + Clone) -> StructArray {
    structure(vec![
        ("parameters", parameters(rows.clone().map(|_| &[][..]))),
        col!(
            "isolation_window_target",
            Float32Array,
            rows.clone().map(|w| (w.target > 0.0).then_some(w.target))
        ),
        col!(
            "isolation_window_lower_offset",
            Float32Array,
            rows.clone()
                .map(|w| (w.lower_bound > 0.0).then_some(w.target - w.lower_bound))
        ),
        col!(
            "isolation_window_upper_offset",
            Float32Array,
            rows.map(|w| (w.upper_bound > 0.0).then_some(w.upper_bound - w.target))
        ),
    ])
}

fn write_precursors<'a>(
    dir: &Path,
    files: &mut Vec<Entry>,
    entity: &'static str,
    parents: impl Iterator<Item = &'a [Precursor]>,
) -> io::Result<()> {
    let precursors: Vec<_> = parents
        .enumerate()
        .flat_map(|(i, p)| {
            p.iter()
                .enumerate()
                .map(move |(j, p)| (i as u64, j as u64, p))
        })
        .collect();
    let windows = windows(precursors.iter().map(|p| &p.2.isolation_window));
    let activation = structure(vec![
        (
            "parameters",
            parameters(precursors.iter().map(|p| p.2.activation.params.as_slice())),
        ),
        col!(
            "dissociation_method",
            StringArray,
            precursors.iter().map(|p| p
                .2
                .activation
                .method()
                .map(|method| format!("MS:{}", method.accession())))
        ),
        col!(
            "collision_energy",
            Float32Array,
            precursors.iter().map(|p| Some(p.2.activation.energy))
        ),
    ]);
    let table = batch(vec![
        col!(
            "source_index",
            UInt64Array,
            precursors.iter().map(|p| Some(p.0))
        ),
        col!(
            "precursor_index",
            UInt64Array,
            precursors.iter().map(|p| Some(p.1))
        ),
        col!(
            "precursor_id",
            StringArray,
            precursors.iter().map(|p| p.2.precursor_id.as_deref())
        ),
        ("isolation_window", Arc::new(windows)),
        ("activation", Arc::new(activation)),
    ]);
    let ions: Vec<_> = precursors
        .iter()
        .flat_map(|&(i, j, p)| {
            p.ions
                .iter()
                .enumerate()
                .map(move |(n, ion)| (i, j, n as u64, ion))
        })
        .collect();
    let parent_name = if entity == "spectrum" {
        "spectra_metadata_precursors.parquet"
    } else {
        "chromatograms_metadata_precursors.parquet"
    };
    write_table(
        dir,
        files,
        Entry {
            name: parent_name,
            entity,
            facet: "precursors",
        },
        table,
    )?;
    let table = batch(vec![
        (
            "parameters",
            parameters(
                ions.iter()
                    .map(|i| i.3.params.as_deref().map(Vec::as_slice).unwrap_or_default()),
            ),
        ),
        col!("source_index", UInt64Array, ions.iter().map(|i| Some(i.0))),
        col!(
            "precursor_index",
            UInt64Array,
            ions.iter().map(|i| Some(i.1))
        ),
        col!(
            "selected_ion_index",
            UInt64Array,
            ions.iter().map(|i| Some(i.2))
        ),
        col!(
            "selected_ion_mz",
            Float64Array,
            ions.iter().map(|i| Some(i.3.mz))
        ),
        col!(
            "peak_intensity",
            Float32Array,
            ions.iter().map(|i| Some(i.3.intensity))
        ),
        col!("charge_state", Int32Array, ions.iter().map(|i| i.3.charge)),
    ]);
    let ion_name = if entity == "spectrum" {
        "spectra_metadata_selected_ions.parquet"
    } else {
        "chromatograms_metadata_selected_ions.parquet"
    };
    write_table(
        dir,
        files,
        Entry {
            name: ion_name,
            entity,
            facet: "selected_ions",
        },
        table,
    )
}

fn column_mapping(entity: &str, facet: &str) -> Vec<Value> {
    let terms: &[(&str, &str, &str, Option<&str>, bool)] = match facet {
        "metadata" if entity == "spectrum" => &[
            ("ms level", "ms_level", "MS:1000511", None, false),
            ("scan polarity", "scan_polarity", "MS:1000465", None, false),
            (
                "spectrum representation",
                "spectrum_representation",
                "MS:1000525",
                None,
                true,
            ),
            ("spectrum type", "spectrum_type", "MS:1000559", None, true),
            (
                "number of data points",
                "number_of_data_points",
                "MS:1003060",
                None,
                false,
            ),
            (
                "number of peaks",
                "number_of_peaks",
                "MS:1003059",
                None,
                false,
            ),
        ],
        "metadata" if entity == WAVELENGTH.entity => &[
            (
                "spectrum representation",
                "spectrum_representation",
                "MS:1000525",
                None,
                true,
            ),
            ("spectrum type", "spectrum_type", "MS:1000559", None, true),
            (
                "number of data points",
                "number_of_data_points",
                "MS:1003060",
                None,
                false,
            ),
        ],
        "metadata" => &[
            ("scan polarity", "scan_polarity", "MS:1000465", None, false),
            (
                "number of data points",
                "number_of_data_points",
                "MS:1003060",
                None,
                false,
            ),
            (
                "chromatogram type",
                "chromatogram_type",
                "MS:1000626",
                None,
                true,
            ),
        ],
        "scans" => &[(
            "scan start time",
            "scan_start_time",
            "MS:1000016",
            Some("UO:0000031"),
            false,
        )],
        _ => &[],
    };
    terms.iter().map(|&(name, path, accession, unit, term)| json!({
        "name": name, "path": path, "accession": accession, "unit": unit, "term_marker": term,
    })).collect()
}
