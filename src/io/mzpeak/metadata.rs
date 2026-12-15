use std::collections::BTreeMap;
use std::io;

use arrow_array::{
    Array, BooleanArray, Float32Array, Float64Array, Int32Array, Int64Array, Int8Array,
    LargeListArray, LargeStringArray, ListArray, StringArray, StringViewArray, StructArray,
    UInt32Array, UInt64Array, UInt8Array,
};
use serde_json::{json, Value as Json};

use crate::meta::{
    Component, ComponentType, DataProcessing, FileMetadataConfig, InstrumentConfiguration,
    MSDataFileMetadata, ProcessingMethod, Sample, ScanSettings, Software, SourceFile,
};
use crate::params::{Param, Unit, Value, CURIE};
use crate::prelude::PrecursorSelection;
use crate::spectrum::{
    IsolationWindow, IsolationWindowState, Precursor, Product, ScanPolarity, SelectedIon,
};

use super::{archive::Archive, invalid};

pub(super) const IMAGE_POSITIONS: [(&str, CURIE, &str); 3] = [
    (
        "opt_IMS_1000050_position_x",
        crate::curie!(IMS:1000050),
        "position x",
    ),
    (
        "opt_IMS_1000051_position_y",
        crate::curie!(IMS:1000051),
        "position y",
    ),
    (
        "opt_IMS_1000052_position_z",
        crate::curie!(IMS:1000052),
        "position z",
    ),
];

#[derive(Clone, Copy)]
pub(super) struct Row<'a>(pub &'a StructArray, pub usize);

impl<'a> Row<'a> {
    pub fn column(self, name: &str) -> Option<&'a dyn Array> {
        let a = self.0.column_by_name(name)?;
        (!a.is_null(self.1)).then_some(a.as_ref())
    }

    pub fn string(self, name: &str) -> Option<&'a str> {
        let array = self.column(name)?.as_any();
        if let Some(a) = array.downcast_ref::<StringArray>() {
            return Some(a.value(self.1));
        }
        if let Some(a) = array.downcast_ref::<LargeStringArray>() {
            return Some(a.value(self.1));
        }
        array
            .downcast_ref::<StringViewArray>()
            .map(|a| a.value(self.1))
    }

    pub fn integer(self, name: &str) -> Option<i64> {
        let array = self.column(name)?.as_any();
        macro_rules! read {
            ($($ty:ty),*) => { $(if let Some(a) = array.downcast_ref::<$ty>() {
                return i64::try_from(a.value(self.1)).ok();
            })* }
        }
        read!(
            UInt64Array,
            UInt32Array,
            UInt8Array,
            Int64Array,
            Int32Array,
            Int8Array
        );
        None
    }

    pub fn float(self, name: &str) -> Option<f64> {
        let array = self.column(name)?.as_any();
        if let Some(a) = array.downcast_ref::<Float64Array>() {
            return Some(a.value(self.1));
        }
        if let Some(a) = array.downcast_ref::<Float32Array>() {
            return Some(f64::from(a.value(self.1)));
        }
        self.integer(name).map(|v| v as f64)
    }

    pub fn boolean(self, name: &str) -> Option<bool> {
        self.column(name)?
            .as_any()
            .downcast_ref::<BooleanArray>()
            .map(|a| a.value(self.1))
    }

    pub fn nested(self, name: &str) -> Option<Self> {
        Some(Self(self.column(name)?.as_any().downcast_ref()?, self.1))
    }

    pub fn list(self, name: &str) -> Option<std::sync::Arc<dyn Array>> {
        let array = self.column(name)?.as_any();
        if let Some(a) = array.downcast_ref::<LargeListArray>() {
            return Some(a.value(self.1));
        }
        array.downcast_ref::<ListArray>().map(|a| a.value(self.1))
    }

    pub fn index(self, name: &str) -> io::Result<usize> {
        self.integer(name)
            .and_then(|i| usize::try_from(i).ok())
            .ok_or_else(|| invalid(format!("missing or invalid mzPeak {name}")))
    }

    pub fn parameter(self) -> Param {
        parameter(
            self.string("name").unwrap_or_default(),
            self.string("accession"),
            self.string("unit"),
            self.nested("value").map(read_value).unwrap_or_default(),
        )
    }

    pub fn parameters(self) -> Vec<Param> {
        let Some(list) = self.list("parameters") else {
            return Vec::new();
        };
        let Some(rows) = list.as_any().downcast_ref::<StructArray>() else {
            return Vec::new();
        };
        (0..rows.len()).map(|i| Row(rows, i).parameter()).collect()
    }
}

fn read_value(row: Row<'_>) -> Value {
    if let Some(v) = row.integer("integer") {
        return Value::Int(v);
    }
    if let Some(v) = row.float("float") {
        return Value::Float(v);
    }
    if let Some(v) = row.boolean("boolean") {
        return Value::Boolean(v);
    }
    row.string("string")
        .map(|v| Value::String(v.into()))
        .unwrap_or_default()
}

pub(super) fn parameter(
    name: &str,
    accession: Option<&str>,
    unit: Option<&str>,
    value: Value,
) -> Param {
    let curie = accession.and_then(|v| v.parse::<CURIE>().ok());
    Param {
        name: name.into(),
        value,
        accession: curie.map(|v| v.accession_int()),
        controlled_vocabulary: curie.map(|v| v.controlled_vocabulary()),
        unit: unit.map(Unit::from_accession).unwrap_or(Unit::Unknown),
    }
}

pub(super) fn polarity(value: Option<i64>) -> ScanPolarity {
    match value {
        Some(1) => ScanPolarity::Positive,
        Some(-1) => ScanPolarity::Negative,
        _ => ScanPolarity::Unknown,
    }
}

pub(super) fn polarity_code(value: ScanPolarity) -> i8 {
    match value {
        ScanPolarity::Positive => 1,
        ScanPolarity::Negative => -1,
        _ => 0,
    }
}

fn isolation_window(row: Row<'_>) -> IsolationWindow {
    let mut result = IsolationWindow::default();
    let Some(window) = row.nested("isolation_window") else {
        return result;
    };
    if let Some(target) = window.float("isolation_window_target") {
        result.target = target as f32;
        result.flags = IsolationWindowState::Explicit;
        if let (Some(lo), Some(hi)) = (
            window.float("isolation_window_lower_offset"),
            window.float("isolation_window_upper_offset"),
        ) {
            result.lower_bound = (target - lo) as f32;
            result.upper_bound = (target + hi) as f32;
            result.flags = IsolationWindowState::Complete;
        }
    }
    result
}

pub(super) fn read_products(archive: &Archive) -> io::Result<BTreeMap<usize, Vec<Product>>> {
    let mut products = BTreeMap::<usize, Vec<Product>>::new();
    if let Some(table) = archive.table("chromatogram", "products")? {
        table.visit(|batch| {
            let rows = StructArray::from(batch.clone());
            for n in 0..rows.len() {
                let row = Row(&rows, n);
                products
                    .entry(row.index("source_index")?)
                    .or_default()
                    .push(Product::new(isolation_window(row)));
            }
            Ok(())
        })?;
    }
    Ok(products)
}

pub(super) fn read_precursors(
    archive: &Archive,
    entity: &str,
) -> io::Result<BTreeMap<usize, Vec<Precursor>>> {
    use crate::meta::DissociationMethodTerm;

    let mut precursors = BTreeMap::<(usize, usize), Precursor>::new();
    if let Some(table) = archive.table(entity, "precursors")? {
        table.visit(|batch| {
            let rows = StructArray::from(batch.clone());
            for i in 0..rows.len() {
                let row = Row(&rows, i);
                let mut precursor = Precursor {
                    precursor_id: row.string("precursor_id").map(str::to_owned),
                    ..Default::default()
                };
                precursor.isolation_window = isolation_window(row);
                if let Some(activation) = row.nested("activation") {
                    precursor.activation.energy =
                        activation.float("collision_energy").unwrap_or_default() as f32;
                    if let Some(method) = activation
                        .string("dissociation_method")
                        .and_then(|s| s.parse::<CURIE>().ok())
                    {
                        if let Some(method) =
                            DissociationMethodTerm::from_accession(method.accession_int())
                        {
                            precursor.activation.methods_mut().push(method);
                        }
                    }
                    precursor.activation.params = activation.parameters();
                }
                precursors.insert(
                    (row.index("source_index")?, row.index("precursor_index")?),
                    precursor,
                );
            }
            Ok(())
        })?;
    }
    if let Some(table) = archive.table(entity, "selected_ions")? {
        let mut ions = BTreeMap::new();
        table.visit(|batch| {
            let rows = StructArray::from(batch.clone());
            for i in 0..rows.len() {
                let row = Row(&rows, i);
                if let Some(mz) = row.float("selected_ion_mz") {
                    let mut ion = SelectedIon {
                        mz,
                        intensity: row.float("peak_intensity").unwrap_or_default() as f32,
                        charge: row
                            .integer("charge_state")
                            .and_then(|v| i32::try_from(v).ok()),
                        ..Default::default()
                    };
                    ion.params = Some(Box::new(row.parameters()));
                    ions.insert(
                        (
                            row.index("source_index")?,
                            row.index("precursor_index")?,
                            row.index("selected_ion_index")?,
                        ),
                        ion,
                    );
                }
            }
            Ok(())
        })?;
        for ((source, precursor, _), ion) in ions {
            precursors
                .get_mut(&(source, precursor))
                .ok_or_else(|| invalid("mzPeak selected ion references a missing precursor"))?
                .add_ion(ion);
        }
    }
    let mut result = BTreeMap::<usize, Vec<Precursor>>::new();
    for ((source, _), precursor) in precursors {
        result.entry(source).or_default().push(precursor);
    }
    Ok(result)
}

fn json_parameters(node: &Json) -> Vec<Param> {
    node.as_array()
        .into_iter()
        .flatten()
        .map(|p| {
            let value = match &p["value"] {
                Json::Bool(v) => Value::Boolean(*v),
                Json::Number(v) => v
                    .as_i64()
                    .map(Value::Int)
                    .or_else(|| v.as_f64().map(Value::Float))
                    .unwrap_or_default(),
                Json::String(v) => Value::String(v.clone()),
                _ => Value::Empty,
            };
            parameter(
                p["name"].as_str().unwrap_or_default(),
                p["accession"].as_str(),
                p["unit"].as_str(),
                value,
            )
        })
        .collect()
}

fn json_parameter(p: &Param) -> Json {
    let value = match &p.value {
        Value::Int(v) => json!(v),
        Value::Float(v) => json!(v),
        Value::Boolean(v) => json!(v),
        Value::Empty => Json::Null,
        other => json!(other.to_string()),
    };
    json!({"name": p.name, "accession": p.curie().map(|c| c.to_string()), "value": value, "unit": p.unit.to_curie().map(|c| c.to_string())})
}

pub(super) fn file_metadata(node: &Json) -> FileMetadataConfig {
    let mut metadata = FileMetadataConfig::default();
    let file = metadata.file_description_mut();
    file.contents = json_parameters(&node["file_description"]["contents"]);
    file.source_files = node["file_description"]["source_files"]
        .as_array()
        .into_iter()
        .flatten()
        .map(|f| SourceFile {
            id: f["id"].as_str().unwrap_or_default().into(),
            name: f["name"].as_str().unwrap_or_default().into(),
            location: f["location"].as_str().unwrap_or_default().into(),
            params: json_parameters(&f["parameters"]),
            ..Default::default()
        })
        .collect();
    *metadata.softwares_mut() = node["software_list"]
        .as_array()
        .into_iter()
        .flatten()
        .map(|s| {
            Software::new(
                s["id"].as_str().unwrap_or_default().into(),
                s["version"].as_str().unwrap_or_default().into(),
                json_parameters(&s["parameters"]),
            )
        })
        .collect();
    *metadata.samples_mut() = json_list(&node["sample_list"])
        .map(|sample| {
            Sample::new(
                json_string(&sample["id"]).unwrap_or_default(),
                json_string(&sample["name"]),
                json_parameters(&sample["parameters"]),
            )
        })
        .collect();
    *metadata.instrument_configurations_mut() = json_list(&node["instrument_configuration_list"])
        .filter_map(|config| {
            let id = u32::try_from(config["id"].as_u64()?).ok()?;
            let components = json_list(&config["components"])
                .map(|component| Component {
                    component_type: match component["component_type"].as_str() {
                        Some("ionsource") => ComponentType::IonSource,
                        Some("analyzer") => ComponentType::Analyzer,
                        Some("detector") => ComponentType::Detector,
                        _ => ComponentType::Unknown,
                    },
                    order: component["order"]
                        .as_u64()
                        .and_then(|v| u8::try_from(v).ok())
                        .unwrap_or_default(),
                    params: json_parameters(&component["parameters"]),
                })
                .collect();
            Some((
                id,
                InstrumentConfiguration {
                    id,
                    components,
                    params: json_parameters(&config["parameters"]),
                    software_reference: json_string(&config["software_id"]).unwrap_or_default(),
                    scan_settings_reference: json_string(&config["scan_settings_id"]),
                    ..Default::default()
                },
            ))
        })
        .collect();
    *metadata.data_processings_mut() = json_list(&node["data_processing_method_list"])
        .map(|process| DataProcessing {
            id: json_string(&process["id"]).unwrap_or_default(),
            methods: json_list(&process["methods"])
                .map(|method| {
                    ProcessingMethod::new(
                        method["order"]
                            .as_i64()
                            .and_then(|v| i8::try_from(v).ok())
                            .unwrap_or_default(),
                        json_string(&method["software_id"]).unwrap_or_default(),
                        json_parameters(&method["parameters"]),
                    )
                })
                .collect(),
        })
        .collect();
    if let Some(settings) = metadata.scan_settings_mut() {
        *settings = json_list(&node["scan_settings_list"])
            .map(|s| ScanSettings {
                id: json_string(&s["id"]).unwrap_or_default(),
                params: json_parameters(&s["parameters"]),
                source_file_refs: json_list(&s["source_file_ids"])
                    .filter_map(json_string)
                    .collect(),
                ..Default::default()
            })
            .collect();
    }
    let default_instrument = node["run"]["default_instrument_configuration_id"]
        .as_u64()
        .and_then(|v| u32::try_from(v).ok())
        .filter(|id| metadata.instrument_configurations().contains_key(id));
    if let Some(run) = metadata.run_description_mut() {
        let data = &node["run"];
        run.id = json_string(&data["id"]);
        run.default_data_processing_id = json_string(&data["default_data_processing_id"]);
        run.default_source_file_id = json_string(&data["default_source_file_id"]);
        run.default_instrument_id = default_instrument;
        run.start_time = data["start_time"].as_str().and_then(|v| v.parse().ok());
        run.params = json_parameters(&data["parameters"]);
    }
    metadata
}

fn json_list(node: &Json) -> impl Iterator<Item = &Json> {
    node.as_array().into_iter().flatten()
}

fn json_string(value: &Json) -> Option<String> {
    value.as_str().map(str::to_owned)
}

pub(super) fn encode_file_metadata(source: &impl MSDataFileMetadata) -> Json {
    let file = source.file_description();
    let source_files: Vec<_> = file
        .source_files
        .iter()
        .map(|f| {
            let params: Vec<_> = f
                .params
                .iter()
                .chain(f.file_format.iter())
                .chain(f.id_format.iter())
                .map(json_parameter)
                .collect();
            json!({"id": f.id, "name": f.name, "location": f.location, "parameters": params})
        })
        .collect();
    let software: Vec<_> = source.softwares().iter().map(|s| json!({
        "id": s.id, "version": s.version, "parameters": s.params.iter().map(json_parameter).collect::<Vec<_>>(),
    })).collect();
    let mut instruments: Vec<_> = source.instrument_configurations().values().collect();
    instruments.sort_by_key(|config| config.id);
    let instruments: Vec<_> = instruments.iter().map(|config| json!({
        "id": config.id, "software_id": config.software_reference, "scan_settings_id": config.scan_settings_reference,
        "parameters": config.params.iter().map(json_parameter).collect::<Vec<_>>(),
        "components": config.components.iter().map(|c| json!({
            "component_type": c.component_type.to_string().to_ascii_lowercase(), "order": c.order,
            "parameters": c.params.iter().map(json_parameter).collect::<Vec<_>>(),
        })).collect::<Vec<_>>(),
    })).collect();
    let samples: Vec<_> = source.samples().iter().map(|sample| json!({
        "id": sample.id, "name": sample.name, "parameters": sample.params.iter().map(json_parameter).collect::<Vec<_>>(),
    })).collect();
    let processes: Vec<_> = source
        .data_processings()
        .iter()
        .map(|process| {
            json!({
                "id": process.id,
                "methods": process.methods.iter().map(|m| json!({
                    "order": m.order, "software_id": m.software_reference,
                    "parameters": m.params.iter().map(json_parameter).collect::<Vec<_>>(),
                })).collect::<Vec<_>>(),
            })
        })
        .collect();
    let settings: Vec<_> = source
        .scan_settings()
        .into_iter()
        .flatten()
        .map(|s| {
            json!({
                "id": s.id, "source_file_ids": s.source_file_refs,
                "parameters": s.params.iter().map(json_parameter).collect::<Vec<_>>(),
            })
        })
        .collect();
    let run = source
        .run_description()
        .map(|run| {
            json!({
                "id": run.id.as_deref().unwrap_or("run"),
                "default_data_processing_id": run.default_data_processing_id,
                "default_instrument_configuration_id": run.default_instrument_id,
                "default_source_file_id": run.default_source_file_id,
                "start_time": run.start_time.map(|t| t.to_string()),
                "parameters": run.params.iter().map(json_parameter).collect::<Vec<_>>(),
            })
        })
        .unwrap_or_else(|| json!({"id": "run", "parameters": []}));
    json!({
        "version": "0.9.0",
        "file_description": {"contents": file.contents.iter().map(json_parameter).collect::<Vec<_>>(), "source_files": source_files},
        "run": run,
        "software_list": software,
        "cv_list": [
            {"id": "MS", "uri": "http://purl.obolibrary.org/obo/ms.obo", "full_name": "PSI-MS"},
            {"id": "UO", "uri": "http://purl.obolibrary.org/obo/uo.obo", "full_name": "Units Ontology"}
        ],
        "sample_list": samples, "instrument_configuration_list": instruments,
        "scan_settings_list": settings, "data_processing_method_list": processes,
    })
}
