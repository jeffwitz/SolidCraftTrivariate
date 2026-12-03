//! Canonical encoding and replay for native `treat_edges_v1` operations.

use super::request::construct_treat_edges_geometry;
use super::{
    EdgeOperation, EdgeTreatmentRequest, EdgeTreatmentSelection, RationalMeasure, RegularityMode,
    SelectionTarget,
};
use crate::json::{object, Json};

const DEFAULT_APPROXIMATION_MM: RationalMeasure = RationalMeasure {
    numerator: 1,
    denominator: 1_000,
};

/// Store one native treatment with its semantic selection and exact sizes.
pub(crate) fn encode_treat_edges_v1(request: &EdgeTreatmentRequest) -> Json {
    let selection = match &request.selection.target {
        SelectionTarget::Edge {
            adjacent_design_faces,
            piece_index,
        } => object([
            ("kind", Json::String("edge".into())),
            (
                "adjacent_design_faces",
                Json::Array(
                    adjacent_design_faces
                        .iter()
                        .cloned()
                        .map(Json::String)
                        .collect(),
                ),
            ),
            ("piece_index", Json::Number(piece_index.to_string())),
            (
                "include_tangent_chain",
                request
                    .selection
                    .include_tangent_chain
                    .map(Json::Bool)
                    .unwrap_or(Json::Null),
            ),
        ]),
        SelectionTarget::Face { design_face } => object([
            ("kind", Json::String("face".into())),
            ("design_face", Json::String(design_face.clone())),
            (
                "include_tangent_chain",
                request
                    .selection
                    .include_tangent_chain
                    .map(Json::Bool)
                    .unwrap_or(Json::Null),
            ),
        ]),
        SelectionTarget::OuterCapEdges {
            design_face,
            lateral_faces,
        } => object([
            ("kind", Json::String("outer_cap_edges".into())),
            ("design_face", Json::String(design_face.clone())),
            (
                "lateral_faces",
                Json::Array(lateral_faces.iter().cloned().map(Json::String).collect()),
            ),
            (
                "include_tangent_chain",
                request
                    .selection
                    .include_tangent_chain
                    .map(Json::Bool)
                    .unwrap_or(Json::Null),
            ),
        ]),
        SelectionTarget::Vertex { design_vertex } => object([
            ("kind", Json::String("vertex".into())),
            ("design_vertex", Json::String(design_vertex.clone())),
            (
                "include_tangent_chain",
                request
                    .selection
                    .include_tangent_chain
                    .map(Json::Bool)
                    .unwrap_or(Json::Null),
            ),
        ]),
    };
    let sizes = match request.operation {
        EdgeOperation::Fillet { radius_mm } => vec![rational_json(radius_mm)],
        EdgeOperation::Chamfer {
            setback_first_mm,
            setback_second_mm,
        } => vec![
            rational_json(setback_first_mm),
            rational_json(setback_second_mm),
        ],
    };
    let operation = object([
        (
            "kind",
            Json::String(
                match request.operation {
                    EdgeOperation::Fillet { .. } => "fillet",
                    EdgeOperation::Chamfer { .. } => "chamfer",
                }
                .into(),
            ),
        ),
        ("sizes_mm", Json::Array(sizes)),
    ]);
    let tolerance = request
        .approximation_override_mm
        .unwrap_or(DEFAULT_APPROXIMATION_MM);
    object([
        ("engine", Json::String("treat_edges_v1".into())),
        ("selection_space", Json::String("current".into())),
        ("selection", selection),
        ("operation", operation),
        ("approximation_tolerance_mm", rational_json(tolerance)),
        (
            "approximation_override_mm",
            request
                .approximation_override_mm
                .map(rational_json)
                .unwrap_or(Json::Null),
        ),
        (
            "regularity",
            Json::String(
                match request.regularity {
                    RegularityMode::Geometric => "geometric",
                    RegularityMode::Analysis => "analysis",
                }
                .into(),
            ),
        ),
    ])
}

/// Replay a new treatment record as geometry only; the outer history layer
/// attaches the already-existing root and operation sequence.
pub(crate) fn replay_treat_edges_v1(current: &Json, record: &Json) -> Result<Json, &'static str> {
    let request = decode_treat_edges_v1(current, record)?;
    construct_treat_edges_geometry(&request)
        .map(|(model, _)| model)
        .map_err(|_| "treat_edges_v1 replay refused its recorded native request")
}

pub(crate) fn decode_treat_edges_v1(
    current: &Json,
    record: &Json,
) -> Result<EdgeTreatmentRequest, &'static str> {
    if record.field("engine")?.text()? != "treat_edges_v1"
        || record.field("selection_space")?.text()? != "current"
    {
        return Err("invalid treat_edges_v1 history header");
    }
    let selection_json = record.field("selection")?;
    let include_tangent_chain = match selection_json.field("include_tangent_chain") {
        Ok(Json::Bool(value)) => Some(*value),
        Ok(Json::Null) | Err(_) => None,
        _ => return Err("invalid tangent-chain selection flag"),
    };
    let target = match selection_json.field("kind")?.text()? {
        "edge" => {
            let faces = selection_json.field("adjacent_design_faces")?.items()?;
            let [first, second] = faces else {
                return Err("edge selection must name exactly two design faces");
            };
            SelectionTarget::Edge {
                adjacent_design_faces: [first.text()?.to_owned(), second.text()?.to_owned()],
                piece_index: selection_json.field("piece_index")?.number()?,
            }
        }
        "face" => SelectionTarget::Face {
            design_face: selection_json.field("design_face")?.text()?.to_owned(),
        },
        "outer_cap_edges" => SelectionTarget::OuterCapEdges {
            design_face: selection_json.field("design_face")?.text()?.to_owned(),
            lateral_faces: selection_json
                .field("lateral_faces")?
                .items()?
                .iter()
                .map(|s| Ok(s.text()?.to_owned()))
                .collect::<Result<Vec<_>, &'static str>>()?
                .try_into()
                .map_err(|_| "outer perimeter selection requires four lateral faces")?,
        },
        "vertex" => SelectionTarget::Vertex {
            design_vertex: selection_json.field("design_vertex")?.text()?.to_owned(),
        },
        _ => return Err("unknown design selection kind"),
    };
    let operation_json = record.field("operation")?;
    let sizes = operation_json.field("sizes_mm")?.items()?;
    let operation = match operation_json.field("kind")?.text()? {
        "fillet" => {
            let [radius] = sizes else {
                return Err("fillet history record must contain one radius");
            };
            EdgeOperation::Fillet {
                radius_mm: parse_rational(radius)?,
            }
        }
        "chamfer" => {
            let [first, second] = sizes else {
                return Err("chamfer history record must contain two setbacks");
            };
            EdgeOperation::Chamfer {
                setback_first_mm: parse_rational(first)?,
                setback_second_mm: parse_rational(second)?,
            }
        }
        _ => return Err("unknown treat_edges_v1 operation"),
    };
    let tolerance = parse_rational(record.field("approximation_tolerance_mm")?)?;
    let override_value = match record.field("approximation_override_mm")? {
        Json::Null => None,
        value => Some(parse_rational(value)?),
    };
    if tolerance != override_value.unwrap_or(DEFAULT_APPROXIMATION_MM) {
        return Err("approximation tolerance and override disagree");
    }
    let regularity = match record.field("regularity")?.text()? {
        "geometric" => RegularityMode::Geometric,
        "analysis" => RegularityMode::Analysis,
        _ => return Err("unknown regularity mode"),
    };
    Ok(EdgeTreatmentRequest {
        operand: current.clone(),
        selection: EdgeTreatmentSelection {
            target,
            include_tangent_chain,
        },
        operation,
        regularity,
        approximation_override_mm: override_value,
    })
}

fn rational_json(value: RationalMeasure) -> Json {
    Json::Array(vec![
        Json::Number(value.numerator.to_string()),
        Json::Number(value.denominator.to_string()),
    ])
}

fn parse_rational(value: &Json) -> Result<RationalMeasure, &'static str> {
    let [numerator, denominator] = value.items()? else {
        return Err("expected a rational pair");
    };
    let value = RationalMeasure {
        numerator: numerator.number()?,
        denominator: denominator.number()?,
    };
    if value.denominator <= 0 {
        return Err("rational denominator must be positive");
    }
    Ok(value)
}
