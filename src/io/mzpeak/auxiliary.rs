use std::io::{self, Read};

use arrow_array::{Array, StructArray, UInt8Array};
use flate2::read::ZlibDecoder;

use crate::params::{Param, Unit, Value};
use crate::spectrum::{ArrayType, BinaryArrayMap, BinaryDataArrayType, DataArray};

use super::{invalid, metadata::Row};

pub(super) struct AuxiliaryArray {
    pub name: Param,
    pub data: Vec<u8>,
    pub dtype: String,
    pub compression: &'static str,
    pub count: u64,
    pub unit: Option<String>,
    pub parameters: Vec<Param>,
    pub processing: Option<String>,
}

impl AuxiliaryArray {
    pub fn from_array(array: &DataArray) -> io::Result<Self> {
        let dtype = array
            .dtype
            .curie()
            .ok_or_else(|| invalid("unknown mzPeak auxiliary array data type"))?
            .to_string();
        let data = array.decode().map_err(invalid)?.into_owned();
        if data.len() % array.dtype.size_of() != 0 {
            return Err(invalid("misaligned mzPeak auxiliary array data"));
        }
        let count = (data.len() / array.dtype.size_of()) as u64;
        let mut parameters = array.params.as_deref().cloned().unwrap_or_default();
        let mut name = array.name.as_param(Some(array.unit));
        // Preserve an unrecognized CV term stored as a named array by the reader.
        if let ArrayType::NonStandardDataArray { name: kind } = &array.name {
            if let Some(i) = parameters.iter().position(|p| {
                p.name == **kind
                    && p.curie()
                        .is_some_and(|c| ArrayType::from_accession(c).is_none())
            }) {
                name = parameters.remove(i);
            }
        }
        Ok(Self {
            name,
            data,
            dtype,
            compression: "MS:1000576",
            count,
            unit: array.unit.to_curie().map(|c| c.to_string()),
            parameters,
            processing: array.data_processing_reference().map(str::to_owned),
        })
    }
}

pub(super) fn collect_arrays(
    arrays: &BinaryArrayMap,
    coordinate: ArrayType,
    primary_mobility: Option<&ArrayType>,
) -> io::Result<Vec<AuxiliaryArray>> {
    let mut arrays: Vec<_> = arrays
        .iter()
        .filter(|(kind, _)| {
            **kind != coordinate
                && **kind != ArrayType::IntensityArray
                && primary_mobility != Some(*kind)
        })
        .collect();
    arrays.sort_by(|(a, _), (b, _)| a.cmp(b));
    arrays
        .into_iter()
        .map(|(_, array)| AuxiliaryArray::from_array(array))
        .collect()
}

pub(super) fn read_arrays(row: Row<'_>) -> io::Result<Vec<DataArray>> {
    let Some(list) = row.list("auxiliary_arrays") else {
        return Ok(Vec::new());
    };
    let rows = list
        .as_any()
        .downcast_ref::<StructArray>()
        .ok_or_else(|| invalid("invalid mzPeak auxiliary columns"))?;
    (0..rows.len())
        .map(|i| {
            let row = Row(rows, i);
            let name = row
                .nested("name")
                .ok_or_else(|| invalid("missing mzPeak auxiliary array name"))?
                .parameter();
            let known = name
                .curie()
                .and_then(ArrayType::from_accession)
                .filter(|kind| !matches!(kind, ArrayType::NonStandardDataArray { .. }));
            let alternate = match &name.value {
                Value::String(label) if name.accession == Some(1000786) && !label.is_empty() => {
                    label
                }
                _ => &name.name,
            };
            let kind = known
                .clone()
                .unwrap_or_else(|| ArrayType::NonStandardDataArray {
                    name: Box::new(alternate.clone()),
                });
            let dtype = row
                .string("data_type")
                .and_then(|v| v.parse().ok())
                .and_then(BinaryDataArrayType::from_accession)
                .ok_or_else(|| {
                    io::Error::new(
                        io::ErrorKind::Unsupported,
                        "unsupported mzPeak auxiliary data type",
                    )
                })?;
            let data = row
                .list("data")
                .ok_or_else(|| invalid("missing mzPeak auxiliary bytes"))?;
            let data = data
                .as_any()
                .downcast_ref::<UInt8Array>()
                .filter(|v| v.null_count() == 0)
                .ok_or_else(|| invalid("invalid mzPeak auxiliary bytes"))?;
            let length = row.integer("items").and_then(|v| usize::try_from(v).ok());
            let decoded = decode(data.values(), row.string("compression"), dtype, length)?;
            let mut array = DataArray::wrap(&kind, dtype, decoded);
            array.unit = row
                .string("unit")
                .map(Unit::from_accession)
                .unwrap_or(name.unit);
            let mut params = row.parameters();
            if known.is_none() && name.accession != Some(1000786) {
                params.push(name);
            }
            if !params.is_empty() {
                array.params = Some(Box::new(params));
            }
            array.set_data_processing_reference(
                row.string("data_processing_id")
                    .or_else(|| row.string("data_processing_ref"))
                    .map(Into::into),
            );
            Ok(array)
        })
        .collect()
}

fn decode(
    source: &[u8],
    compression: Option<&str>,
    dtype: BinaryDataArrayType,
    items: Option<usize>,
) -> io::Result<Vec<u8>> {
    let expected = items
        .map(|n| {
            n.checked_mul(dtype.size_of())
                .ok_or_else(|| invalid("mzPeak auxiliary length overflow"))
        })
        .transpose()?;
    let read = |mut decoder: BoxedReader<'_>, limit: Option<usize>| -> io::Result<Vec<u8>> {
        let mut data = Vec::new();
        if let Some(limit) = limit {
            decoder
                .take((limit as u64).saturating_add(1))
                .read_to_end(&mut data)?;
            if data.len() > limit {
                return Err(invalid("invalid mzPeak auxiliary decompressed length"));
            }
        } else {
            decoder.read_to_end(&mut data)?;
        }
        Ok(data)
    };
    let (wrapped, numpress) = match compression {
        Some("MS:1002746") => (Some("MS:1000574"), Some("MS:1002312")),
        Some("MS:1002747") => (Some("MS:1000574"), Some("MS:1002313")),
        Some("MS:1002748") => (Some("MS:1000574"), Some("MS:1002314")),
        Some("MS:1003783") => (Some("MS:1003780"), Some("MS:1002312")),
        Some("MS:1003784") => (Some("MS:1003780"), Some("MS:1002313")),
        Some("MS:1003785") => (Some("MS:1003780"), Some("MS:1002314")),
        Some("MS:1002312" | "MS:1002313" | "MS:1002314") => (None, compression),
        other => (other, None),
    };
    let limit = if numpress.is_some() {
        items.map(|count| count.saturating_mul(5).saturating_add(16))
    } else {
        expected
    };
    let data = match wrapped {
        None | Some("MS:1000576") => source.to_vec(),
        Some("MS:1000574") => read(Box::new(ZlibDecoder::new(source)), limit)?,
        Some("MS:1003780") => read(Box::new(zstd::stream::read::Decoder::new(source)?), limit)?,
        _ => {
            return Err(io::Error::new(
                io::ErrorKind::Unsupported,
                "unsupported mzPeak auxiliary compression",
            ))
        }
    };
    let data = if let Some(method) = numpress {
        let mut values = Vec::new();
        if !data.is_empty() {
            if method != "MS:1002313" && data.len() < 8 {
                return Err(invalid("truncated mzPeak Numpress auxiliary data"));
            }
            match method {
                "MS:1002312" => numpress::decode_linear(&data, &mut values),
                "MS:1002313" => numpress::decode_pic(&data, &mut values),
                _ => numpress::decode_slof(&data, &mut values),
            }
            .map_err(invalid)?;
        }
        match dtype {
            BinaryDataArrayType::Float64 => values.into_iter().flat_map(f64::to_le_bytes).collect(),
            BinaryDataArrayType::Float32 => values
                .into_iter()
                .flat_map(|x| (x as f32).to_le_bytes())
                .collect(),
            BinaryDataArrayType::Int32 if method == "MS:1002313" => values
                .into_iter()
                .flat_map(|x| (x as i32).to_le_bytes())
                .collect(),
            BinaryDataArrayType::Int64 if method == "MS:1002313" => values
                .into_iter()
                .flat_map(|x| (x as i64).to_le_bytes())
                .collect(),
            _ => {
                return Err(invalid(
                    "Numpress data type does not match mzPeak auxiliary array",
                ))
            }
        }
    } else {
        data
    };
    if data.len() % dtype.size_of() != 0 || expected.is_some_and(|n| data.len() != n) {
        return Err(invalid(
            "mzPeak auxiliary array length does not match its data type and item count",
        ));
    }
    Ok(data)
}

type BoxedReader<'a> = Box<dyn Read + 'a>;

pub(super) fn merge(target: &mut BinaryArrayMap, source: &[DataArray]) -> io::Result<()> {
    for array in source {
        if target.has_array(&array.name) {
            return Err(invalid(format!("duplicate mzPeak array {}", array.name)));
        }
        target.add(array.clone());
    }
    Ok(())
}
