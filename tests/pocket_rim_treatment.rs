use solidcraft_trivariate::{
    constraint_system::Ratio,
    edge_ops::{request::classify_model, RefusalCode},
    exact::bezier::Q,
    json::{object, Json},
    nurbs_body::{DesignBoundaryRegion, NurbsBody},
    nurbs_interface::BoundaryRegion,
    nurbs_volume::NurbsVolume,
    section_patches::{blind_pocket, CircularBlindPocket, PocketEntry, PocketFrame},
};

fn q(n: i64, d: i64) -> Q {
    Q::new(n.into(), d.into())
}

fn rectangular_prism() -> NurbsBody {
    let knots = vec![Ratio::zero(), Ratio::zero(), Ratio::one(), Ratio::one()];
    let mut controls = Vec::new();
    for i in 0..2 {
        for j in 0..2 {
            for k in 0..2 {
                controls.push([6 * i, 8 * j, 5 * k, 1]);
            }
        }
    }
    let parent = NurbsVolume {
        id: "stock".into(),
        degrees: [1, 1, 1],
        knots: [knots.clone(), knots.clone(), knots],
        shape: [2, 2, 2],
        controls,
    };
    let boundary_regions = (0..3)
        .flat_map(|axis| [false, true].map(move |upper| (axis, upper)))
        .map(|(axis, upper)| DesignBoundaryRegion {
            region: BoundaryRegion {
                parent_id: "stock".into(),
                axis,
                upper,
                domain: [[Ratio::zero(), Ratio::one()]; 2],
            },
            feature: format!("stock/face/{axis}/{upper}"),
            lineage: Json::Null,
            metadata: object([]),
        })
        .collect();
    NurbsBody {
        parents: vec![parent],
        interfaces: Vec::new(),
        boundary_regions,
        embedded_edges: Vec::new(),
    }
}

#[test]
fn blind_pocket_opening_rim_has_no_current_public_treatment_operand_adapter() {
    let source = rectangular_prism();
    let frame = PocketFrame {
        origin: [q(0, 1), q(0, 1), q(0, 1)],
        x_axis: [q(1, 1), q(0, 1), q(0, 1)],
        y_axis: [q(0, 1), q(1, 1), q(0, 1)],
        normal: [q(0, 1), q(0, 1), q(1, 1)],
    };
    let pocket = CircularBlindPocket {
        contour: "pocket".into(),
        operation_id: "pocket-op".into(),
        entity: "circle".into(),
        centre: [q(3, 1), q(4, 1)],
        radius: q(2, 1),
        depth: q(2, 1),
        entry: PocketEntry::Upper,
    };
    let result = blind_pocket(&source, &pocket, &frame).unwrap();
    assert_eq!(result.body.parents.len(), 9);
    let model = result.body.to_json();
    let classification = classify_model(&model);
    println!("classification of blind-pocket NurbsBody JSON: {classification:?}");
    let Err(failure) = classification else {
        panic!("the blind-pocket body unexpectedly entered the edge-treatment classifier");
    };
    assert_eq!(failure.code, RefusalCode::OperandNotNative);
    assert_eq!(failure.details.explanation, "missing object field");
    assert_eq!(result.body.to_json(), model);
}
