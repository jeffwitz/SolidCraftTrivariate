//! Rebuild the desktop stock, through-cut and lip from their placed inputs.
use crate::{
    edge_ops::{request::design_face_name, *},
    embedded_edge_edit::audit_operand,
    face_profile_extrusion::apply_treated_stock_cut,
    interchange,
    json::{object, parse, Json},
};

fn apply(source: Json, target: SelectionTarget, radius: i128) -> Json {
    match treat_edges(EdgeTreatmentRequest {
        operand: source,
        operation: EdgeOperation::Fillet {
            radius_mm: RationalMeasure {
                numerator: radius,
                denominator: 1,
            },
        },
        selection: EdgeTreatmentSelection {
            target,
            include_tangent_chain: None,
        },
        regularity: RegularityMode::Geometric,
        approximation_override_mm: None,
    }) {
        EdgeTreatmentOutcome::Accepted { model, .. } => model,
        EdgeTreatmentOutcome::Refused { code, details, .. } => {
            panic!("{code:?}: {}", details.explanation)
        }
    }
}

#[test]
fn desktop_spline_fillet_replays_in_signed_world_axis_frames() {
    let source = parse(include_str!(
        "../../tests/regressions/rounded_stock_cut_lip/rounded-spline-stock.json"
    ))
    .unwrap();
    let history = source.field("solidcraft_operand").unwrap();
    let root = history.field("root_model").unwrap();
    let mut recipe = match root.clone() {
        Json::Object(f) => f,
        _ => unreachable!(),
    };
    recipe.retain(|k, _| {
        ["outer", "height_mm", "operations", "base_operation_id"].contains(&k.as_str())
    });
    recipe.insert("family".into(), root.field("schema").unwrap().clone());
    let recipe = Json::Object(recipe);
    let cut = &history.field("operations").unwrap().items().unwrap()[1];
    let ids = cut
        .field("entity_ids")
        .unwrap()
        .items()
        .unwrap()
        .iter()
        .map(|j| j.text().unwrap().to_owned())
        .collect::<Vec<_>>();
    let op_id = cut.field("operation_id").unwrap().text().unwrap();
    let cap = design_face_name("stock-op", "cap_end", None);
    let lip = SelectionTarget::Edge {
        adjacent_design_faces: [
            cap.clone(),
            design_face_name(op_id, "through_wall", Some("s1")),
        ],
        piece_index: 0,
    };
    let baseline = audit_operand(&apply(source.clone(), lip.clone(), 1)).unwrap();
    for (perm, sgn) in [([2, 0, 1], [1_i64, 1, 1]), ([0, 2, 1], [1, -1, 1])] {
        let matrix = std::array::from_fn::<_, 3, _>(|i| {
            std::array::from_fn::<_, 3, _>(|k| if k == perm[i] { sgn[i] } else { 0 })
        });
        let shift = [3_i64, -7, 11];
        let transform = parse(&format!(
            r#"{{"matrix":{matrix:?},"translation":{shift:?},"denominator":1}}"#
        ))
        .unwrap();
        let base = interchange::build(&object([
            ("family", Json::String("affine_image_v1".into())),
            ("source", recipe.clone()),
            ("transform", transform),
        ]))
        .unwrap();
        let rounded = apply(
            base,
            SelectionTarget::Face {
                design_face: cap.clone(),
            },
            2,
        );
        let mut profile =
            crate::face_profile_audit::parse_recipe(cut.field("profile").unwrap()).unwrap();
        for (i, row) in profile.frame.iter_mut().enumerate() {
            let local = *row;
            *row = std::array::from_fn(|w| {
                sgn[w] as f64 * local[perm[w]] + if i == 0 { shift[w] as f64 } else { 0. }
            });
        }
        let through = apply_treated_stock_cut(&rounded, &profile, op_id, &ids).unwrap();
        let body = audit_operand(&apply(through, lip.clone(), 1)).unwrap();
        assert_eq!(body.parents.len(), baseline.parents.len());
        for p in &baseline.parents {
            let placed = body.parents.iter().find(|q| q.id == p.id).unwrap();
            assert_eq!(p.degrees, placed.degrees);
            assert_eq!(p.knots, placed.knots);
            assert_eq!(p.shape, placed.shape);
            let w0 = i128::from(p.controls[0][3]);
            let wp0 = i128::from(placed.controls[0][3]);
            for (h, y) in p.controls.iter().zip(&placed.controls) {
                assert_eq!(
                    i128::from(h[3]) * wp0,
                    i128::from(y[3]) * w0,
                    "relative weights on {}",
                    p.id
                );
                for w in 0..3 {
                    let mapped = i128::from(sgn[w]) * i128::from(h[perm[w]])
                        + i128::from(shift[w]) * i128::from(h[3]);
                    assert_eq!(
                        mapped * i128::from(y[3]),
                        i128::from(y[w]) * i128::from(h[3]),
                        "parent {}, world coordinate {w}",
                        p.id
                    );
                }
            }
        }
    }
}
