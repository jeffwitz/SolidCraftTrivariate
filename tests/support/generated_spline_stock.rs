//! Independent source recipes for a spline aperture in a rounded rectangular prism.
use solidcraft_trivariate::{
    edge_ops::{request::design_face_name, *},
    face_profile_extrusion::{apply_treated_stock_cut, FaceProfileExtrusion},
    interchange,
    json::{parse, Json},
};

pub fn mm(numerator: i128, denominator: i128) -> RationalMeasure {
    RationalMeasure {
        numerator,
        denominator,
    }
}

pub fn request(
    model: &Json,
    target: SelectionTarget,
    operation: EdgeOperation,
) -> EdgeTreatmentRequest {
    EdgeTreatmentRequest {
        operand: model.clone(),
        operation,
        regularity: RegularityMode::Geometric,
        approximation_override_mm: None,
        selection: EdgeTreatmentSelection {
            target,
            include_tangent_chain: None,
        },
    }
}

pub fn cap(role: &str) -> String {
    design_face_name("stock", role, None)
}
pub fn wall(id: &str) -> String {
    design_face_name("stock", "lateral", Some(id))
}
pub fn lip() -> String {
    design_face_name("aperture", "through_wall", Some("spline"))
}
pub fn edge(a: String, b: String) -> SelectionTarget {
    SelectionTarget::Edge {
        adjacent_design_faces: [a, b],
        piece_index: 0,
    }
}

struct Draw(u64);
impl Draw {
    fn sample(&mut self, n: u64) -> i64 {
        self.0 = self
            .0
            .wrapping_mul(6364136223846793005)
            .wrapping_add(1442695040888963407);
        ((self.0 >> 32) % n) as i64
    }
}

pub fn stock(seed: u64, rational: bool) -> Result<Json, String> {
    generate(seed, rational, false, None)
}

pub fn scalloped_stock(seed: u64) -> Result<Json, String> {
    generate(seed, false, true, None)
}

pub fn opposing_cap_stock(seed: u64) -> Result<Json, String> {
    generate(
        seed,
        false,
        false,
        Some(SelectionTarget::OuterCapEdges {
            design_face: cap("cap_start"),
            lateral_faces: ["south", "east", "north", "west"].map(wall),
        }),
    )
}

pub fn single_opposite_cap_stock(seed: u64) -> Result<Json, String> {
    generate(
        seed,
        false,
        false,
        Some(edge(cap("cap_start"), wall("south"))),
    )
}

fn generate(
    seed: u64,
    rational: bool,
    scalloped: bool,
    opposite: Option<SelectionTarget>,
) -> Result<Json, String> {
    let mut draw = Draw(seed);
    let scale = 1 + draw.sample(2);
    let w = (40 + 2 * draw.sample(5)) * scale;
    let h = (38 + 2 * draw.sample(5)) * scale;
    let z = (12 + 2 * draw.sample(3)) * scale;
    let (x, y) = (draw.sample(11) - 5, draw.sample(13) - 6);
    let (x1, y1) = (x + w, y + h);
    let bounds = [[x as f64, x1 as f64], [y as f64, y1 as f64]];
    let source=parse(&format!(r#"{{"base_operation_id":"stock","family":"sketch_layers_v2","height_mm":{z},"operations":[],"outer":{{"entity_ids":["south","east","north","west"],"id":"outline","vertices":[[{x},{y}],[{x1},{y}],[{x1},{y1}],[{x},{y1}]]}}}}"#)).unwrap();
    let base = interchange::build(&source)?;
    let rounded = match treat_edges(request(
        &base,
        SelectionTarget::OuterCapEdges {
            design_face: cap("cap_end"),
            lateral_faces: ["south", "east", "north", "west"].map(wall),
        },
        EdgeOperation::Fillet {
            radius_mm: mm(2 * scale as i128, 1),
        },
    )) {
        EdgeTreatmentOutcome::Accepted { model, .. } => model,
        EdgeTreatmentOutcome::Refused { code, details, .. } => {
            return Err(format!("outer preparation {code:?} {details:?}"))
        }
    };
    let rounded = if let Some(target) = opposite {
        let size = mm(scale as i128, 1);
        match treat_edges(request(
            &rounded,
            target,
            EdgeOperation::Chamfer {
                setback_first_mm: size,
                setback_second_mm: size,
            },
        )) {
            EdgeTreatmentOutcome::Accepted { model, .. } => model,
            EdgeTreatmentOutcome::Refused { code, details, .. } => {
                return Err(format!("opposite cap preparation {code:?} {details:?}"))
            }
        }
    } else {
        rounded
    };
    let (points, tangents) = if scalloped {
        let points = vec![
            [8., 0.],
            [4., 2.],
            [0., 6.],
            [-4., 3.],
            [-8., 0.],
            [-4., -3.],
            [0., -6.],
            [4., -3.],
        ];
        let count = points.len();
        let tangents = (0..count)
            .map(|i| {
                std::array::from_fn(|k| {
                    (points[(i + 1) % count][k] - points[(i + count - 1) % count][k]) / 8.
                })
            })
            .collect();
        (points, tangents)
    } else {
        match seed % 3 {
            0 => (
                vec![[8., 0.], [0., 6.], [-8., 0.], [0., -6.]],
                vec![[0., 3.], [-4., 0.], [0., -3.], [4., 0.]],
            ),
            1 => (
                vec![[8., 0.], [-3., 6.], [-5., -5.]],
                vec![[0., 5.], [-5., -1.], [4., -3.]],
            ),
            _ => (
                vec![[7., 0.], [1., 7.], [-7., 1.], [-2., -5.]],
                vec![[0., 4.], [-3., 1.], [-1., -3.], [4., -1.]],
            ),
        }
    };
    // Change the relative curvature of individual pieces independently of
    // the placement and global shear. One tangent is shared at each vertex.
    let mut local = Draw(seed ^ 0x4af01);
    let tangent_scales: Vec<_> = (0..points.len())
        .map(|_| {
            if rational {
                (15 + local.sample(3)) as f64 / 16.
            } else {
                1.
            }
        })
        .collect();
    let weights: Vec<_> = (0..points.len())
        .map(|_| {
            if rational {
                (13 + local.sample(3)) as f64 / 16.
            } else {
                1.
            }
        })
        .collect();
    let dx = (draw.sample(5) - 2) as f64;
    let dy = (draw.sample(5) - 2) as f64;
    let shear = (draw.sample(5) - 2) as f64 / 8.;
    let turn = draw.sample(4);
    let f = scale as f64;
    let mut spans = Vec::new();
    for i in 0..points.len() {
        let j = (i + 1) % points.len();
        let handles = [
            points[i],
            std::array::from_fn(|k| points[i][k] + tangents[i][k] * tangent_scales[i]),
            std::array::from_fn(|k| points[j][k] - tangents[j][k] * tangent_scales[j]),
            points[j],
        ];
        spans.push(
            handles
                .iter()
                .enumerate()
                .map(|(k, &[u, v])| {
                    let mut p = [u + v * shear, v];
                    for _ in 0..turn {
                        p = [-p[1], p[0]];
                    }
                    let weight = if k == 1 { weights[i] } else { 1. };
                    [
                        (x as f64 + w as f64 / 2. + dx + p[0] * f) * weight,
                        (y as f64 + h as f64 / 2. + dy + p[1] * f) * weight,
                        weight,
                    ]
                })
                .collect::<Vec<_>>(),
        );
    }
    if draw.sample(2) == 0 {
        spans.reverse();
        for span in &mut spans {
            span.reverse();
        }
    }
    let ids = vec!["spline".to_owned(); spans.len()];
    let profile = FaceProfileExtrusion {
        operation: "cut".into(),
        spans,
        bounds,
        thickness: z as f64,
        depth: z as f64,
        tolerance: 1e-6,
        frame: [[0., 0., z as f64], [1., 0., 0.], [0., 1., 0.], [0., 0., 1.]],
    };
    apply_treated_stock_cut(&rounded, &profile, "aperture", &ids).map_err(str::to_owned)
}
