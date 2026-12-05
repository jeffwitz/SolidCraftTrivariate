//! Through-cuts from a cap of a prepared native operand
//! (`embedded_edge_edit::cut_through_cap`): the section is rebuilt with the
//! new removal and the recorded edge treatments are replayed.

use solidcraft_trivariate::{
    edge_ops::{
        self, EdgeOperation, EdgeTreatmentOutcome, EdgeTreatmentRequest, EdgeTreatmentSelection,
        RationalMeasure, RegularityMode, SelectionTarget,
    },
    embedded_edge_census::census,
    embedded_edge_edit::{audit_operand, cut_through_cap, prepare_operand, CapThroughCut},
    embedded_edge_prepare::PreparationPolicy,
    interchange,
    json::{parse, Json},
};

fn recipe(name: &str) -> Json {
    let path = format!(
        "{}/tests/references/solidcraft-recipes/{name}.recipe.json",
        env!("CARGO_MANIFEST_DIR")
    );
    parse(&std::fs::read_to_string(path).unwrap()).unwrap()
}

/// Design-face pair and piece of the vertical edge between two outline entities.
fn vertical_edge(source: &Json, first: &str, second: &str) -> ([String; 2], usize) {
    let report = census(source).unwrap();
    for chain in report.field("chains").unwrap().items().unwrap() {
        let faces: Vec<String> = chain
            .field("design_faces")
            .unwrap()
            .items()
            .unwrap()
            .iter()
            .map(|v| v.text().unwrap().to_owned())
            .collect();
        if chain.field("class").unwrap().text().unwrap() == "V"
            && faces.iter().any(|f| f.contains(&format!("\"{first}\"")))
            && faces.iter().any(|f| f.contains(&format!("\"{second}\"")))
        {
            return ([faces[0].clone(), faces[1].clone()], 0);
        }
    }
    panic!("no vertical edge between {first} and {second}");
}

fn fillet(model: &Json, edge: &([String; 2], usize), radius: (i64, i64)) -> Json {
    let request = EdgeTreatmentRequest {
        operand: model.clone(),
        selection: EdgeTreatmentSelection {
            target: SelectionTarget::Edge {
                adjacent_design_faces: edge.0.clone(),
                piece_index: edge.1,
            },
            include_tangent_chain: Some(false),
        },
        operation: EdgeOperation::Fillet {
            radius_mm: RationalMeasure {
                numerator: radius.0.into(),
                denominator: radius.1.into(),
            },
        },
        regularity: RegularityMode::Geometric,
        approximation_override_mm: None,
    };
    match edge_ops::treat_edges(request) {
        EdgeTreatmentOutcome::Accepted { model, .. } => model,
        EdgeTreatmentOutcome::Refused { code, .. } => panic!("fillet refused: {code:?}"),
    }
}

/// A closed cubic loop through three points (Catmull-Rom spans, w = 1).
fn closed_loop(points: &[[f64; 2]]) -> Vec<Vec<[f64; 3]>> {
    let n = points.len();
    (0..n)
        .map(|i| {
            let [p0, p1, p2, p3] = [n - 1, 0, 1, 2].map(|k| points[(i + k) % n]);
            let c1 = [0, 1].map(|a| p1[a] + (p2[a] - p0[a]) / 6.0);
            let c2 = [0, 1].map(|a| p2[a] - (p3[a] - p1[a]) / 6.0);
            vec![
                [p1[0], p1[1], 1.0],
                [c1[0], c1[1], 1.0],
                [c2[0], c2[1], 1.0],
                [p2[0], p2[1], 1.0],
            ]
        })
        .collect()
}

const TOP: [[f64; 3]; 4] = [
    [0.0, 0.0, 6.0],
    [1.0, 0.0, 0.0],
    [0.0, 1.0, 0.0],
    [0.0, 0.0, 1.0],
];

fn cut<'a>(
    spans: &'a [Vec<[f64; 3]>],
    ids: &'a [String],
    frame: [[f64; 3]; 4],
    depth: f64,
) -> CapThroughCut<'a> {
    CapThroughCut {
        spans,
        frame,
        depth_mm: depth,
        entity_ids: ids,
        cut_id: "F2-cut",
    }
}

#[test]
fn through_cut_keeps_an_existing_reentrant_fillet() {
    let source = interchange::build(&recipe("gen03")).unwrap();
    let (prepared, _) = prepare_operand(&source, &PreparationPolicy::default()).unwrap();
    let edge = vertical_edge(&source, "gen03-outline-2", "gen03-outline-3");
    let treated = fillet(&prepared, &edge, (1, 2));
    let spans = closed_loop(&[[5.0, 29.0], [7.0, 24.0], [7.0, 29.0]]);
    let ids = vec!["s1".to_owned(); spans.len()];
    let result = cut_through_cap(&treated, &cut(&spans, &ids, TOP, 100.0))
        .unwrap_or_else(|f| panic!("{:?}: {}", f.code, f.details.explanation));
    audit_operand(&result).unwrap();
    assert_eq!(result.field("operations"), treated.field("operations"));
    // Equal to cutting first and treating the same design edge afterwards.
    let new_source = result.field("source_model").unwrap();
    let (direct, _) = prepare_operand(new_source, &PreparationPolicy::default()).unwrap();
    assert_eq!(fillet(&direct, &edge, (1, 2)), result);
}

/// The new section is re-planned: a treatment whose size exceeds the
/// capacity of the new partition is not rebuilt and the cut is refused with
/// the failing treatment named (here a 1 mm reentrant fillet, whose fold
/// shrinks from more than 1 mm to between 1/2 and 1 mm).
#[test]
fn a_treatment_that_cannot_be_rebuilt_refuses_the_cut() {
    let source = interchange::build(&recipe("gen03")).unwrap();
    let (prepared, _) = prepare_operand(&source, &PreparationPolicy::default()).unwrap();
    let edge = vertical_edge(&source, "gen03-outline-2", "gen03-outline-3");
    let treated = fillet(&prepared, &edge, (1, 1));
    let spans = closed_loop(&[[5.0, 29.0], [7.0, 24.0], [7.0, 29.0]]);
    let ids = vec!["s1".to_owned(); spans.len()];
    let failure = cut_through_cap(&treated, &cut(&spans, &ids, TOP, 100.0)).unwrap_err();
    assert!(
        failure
            .details
            .explanation
            .contains("existing treatment 1 of 1 (fillet 1 mm)"),
        "{}",
        failure.details.explanation
    );
}

#[test]
fn cuts_outside_the_admitted_class_are_refused() {
    let source = interchange::build(&recipe("gen03")).unwrap();
    let (prepared, _) = prepare_operand(&source, &PreparationPolicy::default()).unwrap();
    let spans = closed_loop(&[[5.0, 29.0], [7.0, 24.0], [7.0, 29.0]]);
    let ids = vec!["s1".to_owned(); spans.len()];
    let blind = cut_through_cap(&prepared, &cut(&spans, &ids, TOP, 3.0));
    assert!(blind.is_err(), "blind cut");
    let mut side = TOP;
    side[3] = [1.0, 0.0, 0.0];
    assert!(
        cut_through_cap(&prepared, &cut(&spans, &ids, side, 100.0)).is_err(),
        "side face"
    );
    // A loop crossing the outline is not a removal inside the section.
    let crossing = closed_loop(&[[-3.0, 29.0], [7.0, 24.0], [7.0, 29.0]]);
    let ids3 = vec!["s1".to_owned(); crossing.len()];
    assert!(
        cut_through_cap(&prepared, &cut(&crossing, &ids3, TOP, 100.0)).is_err(),
        "crossing"
    );
}

#[test]
#[ignore = "diagnostic"]
fn print_reentrant_capacity_after_cut() {
    let base = recipe("gen03");
    let source = interchange::build(&base).unwrap();
    let edge = vertical_edge(&source, "gen03-outline-2", "gen03-outline-3");
    let (prepared, _) = prepare_operand(&source, &PreparationPolicy::default()).unwrap();
    let spans = closed_loop(&[[5.0, 29.0], [7.0, 24.0], [7.0, 29.0]]);
    let ids = vec!["s1".to_owned(); spans.len()];
    let cut_model = cut_through_cap(&prepared, &cut(&spans, &ids, TOP, 100.0)).unwrap();
    let blocks = |s: &Json| s.field("blocks").unwrap().items().unwrap().len();
    eprintln!(
        "blocks before {} after {}",
        blocks(&source),
        blocks(cut_model.field("source_model").unwrap())
    );
    for (label, model) in [("before", &prepared), ("after", &cut_model)] {
        for d in [1, 2, 4, 8, 16, 32, 64] {
            let request = EdgeTreatmentRequest {
                operand: model.clone(),
                selection: EdgeTreatmentSelection {
                    target: SelectionTarget::Edge {
                        adjacent_design_faces: edge.0.clone(),
                        piece_index: 0,
                    },
                    include_tangent_chain: Some(false),
                },
                operation: EdgeOperation::Fillet {
                    radius_mm: RationalMeasure {
                        numerator: 1,
                        denominator: d,
                    },
                },
                regularity: RegularityMode::Geometric,
                approximation_override_mm: None,
            };
            let ok = matches!(
                edge_ops::treat_edges(request),
                EdgeTreatmentOutcome::Accepted { .. }
            );
            eprintln!("{label} fillet 1/{d}: {ok}");
            if ok {
                break;
            }
        }
    }
}

/// The periodic fit spline SolidCraft gives for the points (5, 29), (7, 24),
/// (7, 29): its three cubic spans as the plugin extracts them.
fn host_spline() -> Vec<Vec<[f64; 3]>> {
    vec![
        vec![
            [5.0, 29.0, 1.0],
            [3.744210329998568, 27.883365779138227, 1.0],
            [5.78901854868801, 23.83537233138096, 1.0],
            [7.0, 24.0, 1.0],
        ],
        vec![
            [7.0, 24.0, 1.0],
            [8.124368050637585, 24.152852952987562, 1.0],
            [8.529919922501506, 27.93727583388573, 1.0],
            [7.0, 29.0, 1.0],
        ],
        vec![
            [7.0, 29.0, 1.0],
            [6.3880320309993985, 29.425089666445707, 1.0],
            [5.4663885749003285, 29.41470753852599, 1.0],
            [5.0, 29.0, 1.0],
        ],
    ]
}

#[test]
fn host_fit_spline_cut_on_a_prepared_operand() {
    let source = interchange::build(&recipe("gen03")).unwrap();
    let (prepared, _) = prepare_operand(&source, &PreparationPolicy::default()).unwrap();
    let spans = host_spline();
    let ids = vec!["s1".to_owned(); spans.len()];
    let result = cut_through_cap(&prepared, &cut(&spans, &ids, TOP, 100.0))
        .unwrap_or_else(|f| panic!("{:?}: {}", f.code, f.details.explanation));
    audit_operand(&result).unwrap();
}
