//! Independently specified curved-rim cases and analytic volume references.
//!
//! Source circles use a single nonuniform-knot rational NURBS entity with
//! unequal weights. Neither the source builder nor the volume reference uses
//! the treatment detector, contact construction, certificate, or report.

use solidcraft_trivariate::{
    edge_ops::{
        request::{classify_model, design_face_name},
        EdgeClass, EdgeOperation, EdgeTreatmentRequest, EdgeTreatmentSelection, RationalMeasure,
        RegularityMode, SelectionTarget,
    },
    json::{self, Json},
};

#[derive(Clone, Copy, Debug)]
pub struct CircleCase {
    pub width: i64,
    pub depth: i64,
    pub height: i64,
    pub radius: i64,
    pub center: [i64; 2],
    pub rotation: usize,
    pub translation: [i64; 3],
    pub scale_numerator: i64,
    pub scale_denominator: i64,
    pub upper: bool,
    pub fillet: bool,
}

const ROTATIONS: [[[i64; 3]; 3]; 6] = [
    [[1, 0, 0], [0, 1, 0], [0, 0, 1]],
    [[0, 1, 0], [0, 0, 1], [1, 0, 0]],
    [[0, 0, 1], [1, 0, 0], [0, 1, 0]],
    [[0, -1, 0], [1, 0, 0], [0, 0, 1]],
    [[0, 0, 1], [0, 1, 0], [-1, 0, 0]],
    [[1, 0, 0], [0, 0, -1], [0, 1, 0]],
];

impl CircleCase {
    pub fn scale(self) -> f64 {
        self.scale_numerator as f64 / self.scale_denominator as f64
    }

    pub fn source_volume(self) -> f64 {
        (self.width as f64 * self.depth as f64
            - std::f64::consts::PI * (self.radius as f64).powi(2))
            * self.height as f64
            * self.scale().powi(3)
    }

    pub fn unplace(self, point: [f64; 3]) -> [f64; 3] {
        std::array::from_fn(|axis| {
            (0..3)
                .map(|row| {
                    ROTATIONS[self.rotation][row][axis] as f64
                        * (point[row] - self.translation[row] as f64)
                        / self.scale()
                })
                .sum()
        })
    }

    pub fn recipe(self, id: &str) -> Json {
        let circle = circle_entity(&format!("curve-{id}"), self.center, [self.radius; 2]);
        let source = json::parse(&format!(
            r#"{{"family":"sketch_layers_v2","base_operation_id":"stock-{id}","outer":{{"id":"outline-{id}","vertices":[[0,0],[{width},0],[{width},{depth}],[0,{depth}]],"entity_ids":["a-{id}","b-{id}","c-{id}","d-{id}"]}},"operations":[{{"id":"hole-{id}","operation_id":"cut-{id}","operation":"remove","z_interval_mm":[0,{height}],"nurbs_entities":[{circle}]}}],"height_mm":{height}}}"#,
            width = self.width, depth = self.depth, height = self.height,
        )).unwrap();
        placed_recipe(
            source,
            self.rotation,
            self.scale_numerator,
            self.scale_denominator,
            self.translation,
        )
    }

    pub fn request(
        self,
        model: Json,
        id: &str,
        unscaled_size: RationalMeasure,
    ) -> EdgeTreatmentRequest {
        let size = RationalMeasure {
            numerator: unscaled_size.numerator * i128::from(self.scale_numerator),
            denominator: unscaled_size.denominator * i128::from(self.scale_denominator),
        };
        rim_request(
            model,
            &format!("cut-{id}"),
            &format!("curve-{id}"),
            self.upper,
            operation(self.fillet, size),
        )
    }
}

pub fn circle_entity(id: &str, center: [i64; 2], radii: [i64; 2]) -> String {
    let controls = [
        (1, 0, 1),
        (1, 1, 1),
        (0, 2, 2),
        (-2, 2, 2),
        (-4, 0, 4),
        (-4, -4, 4),
        (0, -8, 8),
        (8, -8, 8),
        (16, 0, 16),
    ]
    .map(|(x, y, w)| {
        format!(
            "[{},{},{w}]",
            center[0] * w + radii[0] * x,
            center[1] * w + radii[1] * y
        )
    })
    .join(",");
    format!(
        r#"{{"id":"{id}","degree":2,"knots":[0,0,0,1,1,3,3,7,7,10,10,10],"controls":[{controls}]}}"#
    )
}

/// A convex closed, noncircular PH cubic. Each quarter has derivative
/// 3*(1-t*t, 2*t), so its speed is exactly 3*(1+t*t). Rotation and translation
/// give perimeter 16*scale and signed area (101/5)*scale^2. The four pieces
/// have matching tangent directions, with the original nonuniform domains.
pub fn ph_loop_entity(id: &str, translation: [i64; 2], scale: i64) -> String {
    let controls = [
        [0, 0],
        [1, 0],
        [2, 1],
        [2, 3],
        [2, 4],
        [1, 5],
        [-1, 5],
        [-2, 5],
        [-3, 4],
        [-3, 2],
        [-3, 1],
        [-2, 0],
        [0, 0],
    ]
    .map(|[x, y]| {
        format!(
            "[{},{},1]",
            translation[0] + scale * x,
            translation[1] + scale * y
        )
    })
    .join(",");
    format!(
        r#"{{"id":"{id}","degree":3,"knots":[0,0,0,0,1,1,1,3,3,3,7,7,7,10,10,10,10],"controls":[{controls}]}}"#
    )
}

pub fn placed_recipe(
    source: Json,
    rotation: usize,
    numerator: i64,
    denominator: i64,
    translation: [i64; 3],
) -> Json {
    let matrix = ROTATIONS[rotation].map(|row| row.map(|entry| entry * numerator));
    let translation = translation.map(|value| value * denominator);
    json::parse(&format!(r#"{{"family":"affine_image_v1","source":{source},"transform":{{"matrix":{matrix:?},"translation":{translation:?},"denominator":{denominator}}}}}"#)).unwrap()
}

pub fn operation(fillet: bool, size: RationalMeasure) -> EdgeOperation {
    if fillet {
        EdgeOperation::Fillet { radius_mm: size }
    } else {
        EdgeOperation::Chamfer {
            setback_first_mm: size,
            setback_second_mm: size,
        }
    }
}

pub fn rim_request(
    model: Json,
    operation_id: &str,
    entity: &str,
    upper: bool,
    operation: EdgeOperation,
) -> EdgeTreatmentRequest {
    let walls = ["lateral", "through_wall", "bore_wall"]
        .map(|role| design_face_name(operation_id, role, Some(entity)));
    let role = if upper { "cap_end" } else { "cap_start" };
    let chain = classify_model(&model)
        .expect("the source must classify")
        .into_iter()
        .find(|chain| {
            chain.class == EdgeClass::C
                && chain
                    .adjacent_design_faces
                    .iter()
                    .any(|face| walls.contains(face))
                && chain.adjacent_design_faces.iter().any(|name| {
                    json::parse(name)
                        .ok()
                        .and_then(|value| {
                            value
                                .items()
                                .ok()
                                .map(|items| items.get(1).and_then(|v| v.text().ok()) == Some(role))
                        })
                        .unwrap_or(false)
                })
        })
        .expect("the chosen curved cap rim has persistent source lineage");
    assert!(
        chain.partition_edges.len() > 1,
        "the selected curved rim must cross blocks"
    );
    EdgeTreatmentRequest {
        operand: model,
        selection: EdgeTreatmentSelection {
            target: SelectionTarget::Edge {
                adjacent_design_faces: chain.adjacent_design_faces,
                piece_index: chain.piece_index,
            },
            include_tangent_chain: None,
        },
        operation,
        regularity: RegularityMode::Geometric,
        approximation_override_mm: None,
    }
}

/// A cap-rim normal section has area A and first moment M about the wall.
/// Revolving that section at radius R removes 2*pi*(R*A +/- M): '+' for a
/// bore, '-' for a convex outer rim. This retains the curvature correction.
pub fn removed_circle_volume(fillet: bool, radius: f64, size: f64, bore: bool) -> f64 {
    removed_closed_curve_volume(fillet, 2.0 * std::f64::consts::PI * radius, size, bore)
}

/// A simple convex closed profile has total signed curvature 2*pi. The same
/// section-area/first-moment formula applies to noncircular normal bands.
pub fn removed_closed_curve_volume(fillet: bool, perimeter: f64, size: f64, bore: bool) -> f64 {
    let pi = std::f64::consts::PI;
    let (area, first_moment) = if fillet {
        (
            size.powi(2) * (1.0 - pi / 4.0),
            size.powi(3) * (5.0 / 6.0 - pi / 4.0),
        )
    } else {
        (size.powi(2) / 2.0, size.powi(3) / 6.0)
    };
    perimeter * area + 2.0 * pi * if bore { first_moment } else { -first_moment }
}

pub fn seeded_cases() -> Vec<CircleCase> {
    let mut state = 0xc1ac_2026_1201_u64;
    let mut next = |limit: u64| {
        state = state
            .wrapping_mul(6364136223846793005)
            .wrapping_add(1442695040888963407);
        ((state >> 33) % limit) as i64
    };
    (0..50)
        .map(|index| {
            let width = 32 + 4 * next(5);
            let depth = 32 + 4 * next(5);
            let (scale_numerator, scale_denominator) = [(1, 2), (1, 1), (2, 1)][index % 3];
            CircleCase {
                width,
                depth,
                height: 8 + next(9),
                radius: 3 + next(4),
                center: [width / 2 + next(3) - 1, depth / 2 + next(3) - 1],
                rotation: index % 6,
                translation: [next(31) - 15, next(31) - 15, next(31) - 15],
                scale_numerator,
                scale_denominator,
                upper: index % 4 >= 2,
                fillet: index % 2 == 0,
            }
        })
        .collect()
}
