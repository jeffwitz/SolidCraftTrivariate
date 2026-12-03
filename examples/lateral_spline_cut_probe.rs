//! Reproduce a side sketch cut on a stock with a treated transverse opening.
use solidcraft_trivariate::{
    edge_ops::{request::design_face_name, *},
    face_profile_extrusion::{apply_treated_stock_cut, build, FaceProfileExtrusion},
    json::{parse, Json},
};

pub(crate) fn prepared_fixture() -> Json {
    stock_with_edits(4)
}

pub(crate) fn stock_with_edits(count: usize) -> Json {
    let source =
        include_str!("../tests/regressions/rounded_stock_cut_lip/rounded-spline-stock.json");
    let opening = design_face_name("F2/cut", "through_wall", Some("s1"));
    let first_wall = design_face_name("stock-op", "lateral", Some("outer-0"));
    let next_wall = design_face_name("stock-op", "lateral", Some("outer-1"));
    let mut operand = parse(source).unwrap();
    for (cap, wall, fillet, millionths_mm) in [
        ("cap_end", &opening, true, 1000000),
        ("cap_start", &opening, false, 1000000),
        ("cap_start", &first_wall, false, 250000),
        ("cap_start", &next_wall, false, 1000000),
    ]
    .into_iter()
    .take(count)
    {
        let size = RationalMeasure {
            numerator: millionths_mm,
            denominator: 1000000,
        };
        let request = EdgeTreatmentRequest {
            operand,
            operation: if fillet {
                EdgeOperation::Fillet { radius_mm: size }
            } else {
                EdgeOperation::Chamfer {
                    setback_first_mm: size,
                    setback_second_mm: size,
                }
            },
            selection: EdgeTreatmentSelection {
                target: SelectionTarget::Edge {
                    adjacent_design_faces: [design_face_name("stock-op", cap, None), wall.clone()],
                    piece_index: 0,
                },
                include_tangent_chain: None,
            },
            regularity: RegularityMode::Geometric,
            approximation_override_mm: None,
        };
        operand = match treat_edges(request) {
            EdgeTreatmentOutcome::Accepted { model, .. } => model,
            EdgeTreatmentOutcome::Refused { code, details, .. } => panic!("{code:?}: {details:?}"),
        };
    }
    operand
}

pub(crate) fn side_profile_spans() -> Vec<Vec<[f64; 3]>> {
    vec![
        vec![
            [3.2, 8., 1.],
            [22.537987137167203, 9.119655797428527, 1.],
            [41.87597427433441, 10.239311594857053, 1.],
            [38.6, 8., 1.],
        ],
        vec![
            [38.6, 8., 1.],
            [36.4511200071422, 6.531120368782357, 1.],
            [24.572079465685913, 3.616970207129347, 1.],
            [15.8, 3.6, 1.],
        ],
        vec![
            [15.8, 3.6, 1.],
            [11.151738492987592, 3.5910076098975234, 1.],
            [7.375869246493796, 4.395503804948762, 1.],
            [3.6, 5.199999999999999, 1.],
        ],
        vec![[3.6, 5.199999999999999, 1.], [3.2, 8., 1.]],
    ]
}

fn main() {
    let operand = match std::env::args().nth(1) {
        Some(path) => parse(&std::fs::read_to_string(path).unwrap()).unwrap(),
        None => prepared_fixture(),
    };
    let spans = side_profile_spans();
    let ids = ["s1", "s1", "s1", "l7"].map(String::from);
    for depth in [1., 12.] {
        let mut profile = FaceProfileExtrusion {
            spans: spans.clone(),
            frame: [[40., 0., 0.], [0., 1., 0.], [0., 0., 1.], [1., 0., 0.]],
            bounds: [[0., 40.], [0., 20.]],
            thickness: 40.,
            depth,
            operation: "cut".into(),
            tolerance: 0.000001,
        };
        println!(
            "current operand, {depth} mm: {:?}",
            apply_treated_stock_cut(&operand, &profile, "F5/cut", &ids).map(|_| ())
        );
        println!("rectangle comparison: {:?}", build(&profile).map(|_| ()));
        // A standalone tool has its own bounds enclosing its controls.
        profile.bounds = [[-10., 50.], [-10., 30.]];
        println!(
            "enlarged rectangle comparison: {:?}",
            build(&profile).map(|_| ())
        );
        profile.operation = "tool".into();
        println!(
            "standalone tool blocks: {:?}",
            build(&profile).and_then(|v| Ok(v.field("blocks")?.items()?.len()))
        );
    }
}
