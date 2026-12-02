//! Construct and edit the canonical native-parent operand without a CAD host.
use solidcraft_trivariate::{
    edge_ops::{
        self, EdgeOperation, EdgeTreatmentOutcome, EdgeTreatmentRequest, EdgeTreatmentSelection,
        RationalMeasure, RegularityMode, SelectionTarget,
    },
    embedded_edge_edit::{audit_operand, export_operand_step, prepare_operand},
    embedded_edge_prepare::PreparationPolicy,
    interchange,
    json::{self, object, Json},
};

const USAGE: &str = "embedded_edges build RECIPE OUTPUT | prepare MODEL OUTPUT | inspect MODEL | export-step MODEL OUTPUT | fillet MODEL EDGE_INDEX NUM DEN OUTPUT | chamfer MODEL EDGE_INDEX NUM1 DEN1 NUM2 DEN2 OUTPUT";

fn read(path: &str) -> Result<Json, String> {
    json::parse(&std::fs::read_to_string(path).map_err(|e| e.to_string())?).map_err(str::to_owned)
}

fn write(path: &str, content: impl AsRef<[u8]>) -> Result<(), String> {
    if let Some(parent) = std::path::Path::new(path)
        .parent()
        .filter(|p| !p.as_os_str().is_empty())
    {
        std::fs::create_dir_all(parent).map_err(|e| e.to_string())?;
    }
    std::fs::write(path, content).map_err(|e| e.to_string())
}

fn size(n: &str, d: &str) -> Result<RationalMeasure, String> {
    Ok(RationalMeasure {
        numerator: n.parse().map_err(|_| "invalid size numerator")?,
        denominator: d.parse().map_err(|_| "invalid size denominator")?,
    })
}

fn edit(input: &str, index: &str, operation: EdgeOperation, output: &str) -> Result<(), String> {
    let operand = read(input)?;
    let body =
        audit_operand(&operand).map_err(|e| format!("{:?}: {}", e.code, e.details.explanation))?;
    let index = index.parse::<usize>().map_err(|_| "invalid edge index")?;
    let edge = body
        .embedded_edges
        .get(index)
        .ok_or("edge index outside the inspected operand")?;
    let request = EdgeTreatmentRequest {
        operand,
        selection: EdgeTreatmentSelection {
            target: SelectionTarget::Edge {
                adjacent_design_faces: edge.adjacent_design_faces.clone(),
                piece_index: edge.piece_index,
            },
            include_tangent_chain: Some(false),
        },
        operation,
        regularity: RegularityMode::Geometric,
        approximation_override_mm: None,
    };
    match edge_ops::treat_edges(request) {
        EdgeTreatmentOutcome::Accepted { model, report } => {
            write(output, model.to_string())?;
            println!("{report:#?}");
            Ok(())
        }
        EdgeTreatmentOutcome::Refused { code, details, .. } => {
            Err(format!("{code:?}: {}", details.explanation))
        }
    }
}

fn main() -> Result<(), String> {
    let args = std::env::args().skip(1).collect::<Vec<_>>();
    match args.as_slice() {
        [command, input, output] if command == "build" || command == "prepare" => {
            let input = read(input)?;
            let source = if command == "build" {
                interchange::build(&input)?
            } else {
                input
            };
            let (model, report) = prepare_operand(&source, &PreparationPolicy::default())
                .map_err(|e| format!("{:?}: {}", e.code, e.details.explanation))?;
            write(output, model.to_string())?;
            println!("{report:#?}");
            Ok(())
        }
        [command, input] if command == "inspect" => {
            let model = read(input)?;
            let body = audit_operand(&model)
                .map_err(|e| format!("{:?}: {}", e.code, e.details.explanation))?;
            let counts = body.validate_structure()?;
            let json = body.to_json();
            println!(
                "{}",
                object([
                    ("status", Json::String("valid".into())),
                    ("parents", Json::Number(counts.parents.to_string())),
                    ("spans", Json::Number(counts.spans.to_string())),
                    ("controls", Json::Number(counts.controls.to_string())),
                    ("edges", json.field("embedded_edges")?.clone()),
                ])
            );
            Ok(())
        }
        [command, input, output] if command == "export-step" => {
            let step = export_operand_step(&read(input)?)
                .map_err(|e| format!("{:?}: {}", e.code, e.details.explanation))?;
            write(output, step)
        }
        [command, input, index, n, d, output] if command == "fillet" => edit(
            input,
            index,
            EdgeOperation::Fillet {
                radius_mm: size(n, d)?,
            },
            output,
        ),
        [command, input, index, n1, d1, n2, d2, output] if command == "chamfer" => edit(
            input,
            index,
            EdgeOperation::Chamfer {
                setback_first_mm: size(n1, d1)?,
                setback_second_mm: size(n2, d2)?,
            },
            output,
        ),
        _ => Err(USAGE.into()),
    }
}
