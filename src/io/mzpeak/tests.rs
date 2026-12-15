use crate::io::{traits::ChromatogramSource, MZReader, MassSpectrometryFormat};
use crate::prelude::*;
use crate::spectrum::{
    ArrayType, BinaryArrayMap, BinaryDataArrayType, Chromatogram, ChromatogramDescription,
    ChromatogramType, DataArray, ScanEvent, SignalContinuity, Spectrum,
};

use crate::params::{Param, Unit, Value};

use super::{MzPeakLayout, MzPeakWriter};

fn array<T: bytemuck::Pod>(kind: ArrayType, dtype: BinaryDataArrayType, values: &[T]) -> DataArray {
    let mut array = DataArray::from_name_and_type(&kind, dtype);
    array.extend(values).unwrap();
    array
}

#[test]
fn round_trip_spectrum_and_chromatogram() {
    round_trip(MzPeakLayout::Point);
    round_trip(MzPeakLayout::Chunk);
}

fn round_trip(layout: MzPeakLayout) {
    let directory = tempfile::tempdir().unwrap();
    let path = directory.path().join("run.mzpeak");
    let mut writer = MzPeakWriter::with_layout(&path, layout).unwrap();

    let mut arrays = BinaryArrayMap::default();
    arrays.add(array(
        ArrayType::MZArray,
        BinaryDataArrayType::Float64,
        &[100.0, 100.01, 100.02],
    ));
    arrays.add(array(
        ArrayType::IntensityArray,
        BinaryDataArrayType::Float32,
        &[0.0f32, 42.0, 0.0],
    ));
    arrays.add(array(
        ArrayType::RawInverseReducedIonMobilityArray,
        BinaryDataArrayType::Float64,
        &[1.1, 1.2, 1.3],
    ));
    let mut charge = array(
        ArrayType::ChargeArray,
        BinaryDataArrayType::Int32,
        &[1, 2, 1],
    );
    charge.set_data_processing_reference(Some("processing-1".into()));
    charge.params = Some(Box::new(vec![Param {
        name: "test annotation".into(),
        value: Value::String("retained".into()),
        ..Default::default()
    }]));
    arrays.add(charge);
    let mut spectrum = Spectrum {
        arrays: Some(arrays),
        ..Default::default()
    };
    spectrum.description.id = "scan=1".into();
    spectrum.description.ms_level = 1;
    spectrum.description.signal_continuity = SignalContinuity::Profile;
    spectrum.description.acquisition.scans.push(ScanEvent {
        start_time: 2.5,
        ..Default::default()
    });
    spectrum.description.acquisition.scans[0].add_param(super::metadata::parameter(
        "position x",
        Some("IMS:1000050"),
        None,
        Value::Int(7),
    ));
    writer.write_spectrum(&spectrum).unwrap();

    let mut optical = Spectrum::default();
    optical.description.id = "uv=0".into();
    optical.description.signal_continuity = SignalContinuity::Profile;
    let mut optical_arrays = BinaryArrayMap::default();
    optical_arrays.add(array(
        ArrayType::WavelengthArray,
        BinaryDataArrayType::Float64,
        &[200.0, 202.0],
    ));
    optical_arrays.add(array(
        ArrayType::IntensityArray,
        BinaryDataArrayType::Float32,
        &[0.25f32, 0.5],
    ));
    optical.arrays = Some(optical_arrays);
    writer.write_spectrum(&optical).unwrap();

    let mut arrays = BinaryArrayMap::default();
    arrays.add(array(
        ArrayType::TimeArray,
        BinaryDataArrayType::Float64,
        &[2.5, 3.0],
    ));
    let mut intensity = array(
        ArrayType::IntensityArray,
        BinaryDataArrayType::Float32,
        &[42.0f32, 8.0],
    );
    intensity.unit = Unit::AbsorbanceUnit;
    arrays.add(intensity);
    let extra_kind = ArrayType::nonstandard("ms level");
    arrays.add(array(
        extra_kind.clone(),
        BinaryDataArrayType::Int32,
        &[1, 2],
    ));
    let chrom = Chromatogram::new(
        ChromatogramDescription {
            id: "TIC".into(),
            chromatogram_type: ChromatogramType::TotalIonCurrentChromatogram,
            ..Default::default()
        },
        arrays,
    );
    writer.write_chromatogram(&chrom).unwrap();
    writer.finish().unwrap();
    writer.finish().unwrap();

    let mut reader = MZReader::open_path(path).unwrap();
    assert_eq!(reader.as_format(), MassSpectrometryFormat::MzPeak);
    let read = reader.get_spectrum_by_id("scan=1").unwrap();
    assert_eq!(read.start_time(), 2.5);
    assert_eq!(read.ms_level(), 1);
    let arrays = read.raw_arrays().unwrap();
    assert_eq!(&*arrays.mzs().unwrap(), &[100.0, 100.01, 100.02]);
    assert_eq!(&*arrays.intensities().unwrap(), &[0.0, 42.0, 0.0]);
    let charge = arrays.get(&ArrayType::ChargeArray).unwrap();
    assert_eq!(&*charge.to_i32().unwrap(), &[1, 2, 1]);
    assert_eq!(charge.data_processing_reference(), Some("processing-1"));
    assert_eq!(charge.params.as_ref().unwrap()[0].name, "test annotation");
    assert_eq!(
        read.acquisition().scans[0]
            .get_param_by_curie(&crate::curie!(IMS:1000050))
            .unwrap()
            .value
            .to_i64(),
        Ok(7)
    );
    let (mobility, kind) = arrays.ion_mobility().unwrap();
    assert_eq!(kind, ArrayType::RawInverseReducedIonMobilityArray);
    assert_eq!(&*mobility, &[1.1, 1.2, 1.3]);
    let chrom = reader.get_chromatogram_by_id("TIC").unwrap();
    assert_eq!(&*chrom.time().unwrap(), &[2.5, 3.0]);
    assert_eq!(&*chrom.intensity().unwrap(), &[42.0, 8.0]);
    assert_eq!(
        chrom.arrays.get(&ArrayType::IntensityArray).unwrap().unit,
        Unit::AbsorbanceUnit
    );
    assert_eq!(
        &*chrom.arrays.get(&extra_kind).unwrap().to_i32().unwrap(),
        &[1, 2]
    );

    let optical = reader.get_spectrum_by_id("uv=0").unwrap();
    assert_eq!(optical.index(), 1);
    assert_eq!(optical.ms_level(), 0);
    let arrays = optical.raw_arrays().unwrap();
    let wavelength = arrays.get(&ArrayType::WavelengthArray).unwrap();
    assert_eq!(wavelength.unit, Unit::Nanometer);
    assert_eq!(&*wavelength.to_f64().unwrap(), &[200.0, 202.0]);
    assert_eq!(&*arrays.intensities().unwrap(), &[0.25, 0.5]);
}

#[test]
fn deconvoluted_peaks_across_chunks() {
    use mzpeaks::{peak_set::PeakSetVec, DeconvolutedPeak};

    let directory = tempfile::tempdir().unwrap();
    let path = directory.path().join("deconvoluted.mzpeak");
    let mut writer = MzPeakWriter::with_layout(&path, MzPeakLayout::Chunk).unwrap();
    let mut spectrum = Spectrum::default();
    spectrum.description.id = "deconvoluted".into();
    let peaks: Vec<_> = (0..2050)
        .map(|i| {
            DeconvolutedPeak::new(
                1000.0 + f64::from(i),
                i as f32,
                if i % 2 == 0 { 2 } else { 3 },
                i,
            )
        })
        .collect();
    let mut expected = peaks.clone();
    expected.sort_by(|a, b| a.mz().total_cmp(&b.mz()));
    spectrum.deconvoluted_peaks = Some(PeakSetVec::new(peaks));
    writer.write_spectrum(&spectrum).unwrap();
    let mut profile = BinaryArrayMap::default();
    profile.add(array(
        ArrayType::MZArray,
        BinaryDataArrayType::Float64,
        &[100.0, 100.1],
    ));
    profile.add(array(
        ArrayType::IntensityArray,
        BinaryDataArrayType::Float32,
        &[7.0f32, 8.0],
    ));
    spectrum.description.id = "profile-with-peaks".into();
    spectrum.description.signal_continuity = SignalContinuity::Profile;
    spectrum.arrays = Some(profile);
    writer.write_spectrum(&spectrum).unwrap();
    writer.finish().unwrap();

    let mut reader = MZReader::open_path(&path).unwrap();
    let mut separate = super::MzPeakReader::new(path).unwrap();
    let profile = separate.read_spectrum(1).unwrap();
    assert_eq!(
        &*profile.raw_arrays().unwrap().intensities().unwrap(),
        &[7.0, 8.0]
    );
    assert_eq!(
        separate
            .read_peak_arrays(1)
            .unwrap()
            .unwrap()
            .mzs()
            .unwrap()
            .len(),
        2050
    );
    let read = reader.get_spectrum_by_id("deconvoluted").unwrap();
    assert_eq!(read.signal_continuity(), SignalContinuity::Centroid);
    let arrays = read.raw_arrays().unwrap();
    assert!(arrays
        .mzs()
        .unwrap()
        .iter()
        .zip(&expected)
        .all(|(mz, peak)| *mz == peak.mz()));
    let charges = arrays
        .get(&ArrayType::ChargeArray)
        .unwrap()
        .to_i32()
        .unwrap();
    assert_eq!(charges.len(), expected.len());
    assert!(charges
        .iter()
        .zip(&expected)
        .all(|(charge, peak)| *charge == peak.charge));
    assert!(arrays
        .intensities()
        .unwrap()
        .iter()
        .zip(&expected)
        .all(|(intensity, peak)| *intensity == peak.intensity));
}
