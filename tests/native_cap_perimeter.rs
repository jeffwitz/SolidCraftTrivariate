//! Independent geometry checks for a complete rectangular cap treatment.
use num_traits::ToPrimitive;
use solidcraft_trivariate::{
    constraint_system::Ratio,
    edge_ops::{request::design_face_name, *},
    embedded_edge_edit::audit_operand,
    interchange,
    json::Json,
    nurbs_body::NurbsBody,
    nurbs_volume::NurbsVolume,
};
#[allow(dead_code)]
#[path = "references/embedded_edge_corpus.rs"]
mod corpus;
#[path = "references/multiblock_volume.rs"]
mod volume_oracle;

fn point(parent: &NurbsVolume, uvw: [Ratio; 3]) -> [f64; 3] {
    parent
        .evaluate(uvw)
        .unwrap()
        .point
        .map(|x| x.to_f64().unwrap())
}

fn direction(from: [f64; 3], to: [f64; 3]) -> [f64; 3] {
    let v: [f64; 3] = std::array::from_fn(|i| to[i] - from[i]);
    let length = v.iter().map(|x| x * x).sum::<f64>().sqrt();
    v.map(|x| x / length)
}

// Read the four physical mitres from the stored map. For a round, the two
// planar setbacks must be identical and lie on the two prescribed cylinders.
fn check_mitres(before: &NurbsBody, after: &NurbsBody, role: &str, r: f64, round: bool) {
    let cap = &before
        .boundary_regions
        .iter()
        .find(|f| f.lineage.field("role").and_then(Json::text) == Ok(role))
        .unwrap()
        .region;
    let a = cap.axis;
    let [b, c] = [(a + 1) % 3, (a + 2) % 3];
    let original = before.parent(&cap.parent_id).unwrap();
    let edited = after.parent(&cap.parent_id).unwrap();
    let domain = original.domain().unwrap();
    assert_eq!(edited.domain().unwrap(), domain);
    for corner in 0..4 {
        let mut signs = [0; 3];
        signs[a] = usize::from(cap.upper);
        signs[b] = corner % 2;
        signs[c] = corner / 2;
        let corner_uv = std::array::from_fn(|i| domain[i][signs[i]]);
        let origin = point(original, corner_uv);
        let frame: [[f64; 3]; 3] = std::array::from_fn(|i| {
            let mut other = corner_uv;
            other[i] = domain[i][1 - signs[i]];
            direction(origin, point(original, other))
        });
        let mut interior_contact_band = false;
        let mut reached_cap = false;
        for span in edited.knots[a].windows(2).filter(|k| k[0] != k[1]) {
            let (l, h) = (span[0], span[1]);
            let mid = Ratio::new(
                l.numerator() * h.denominator() + h.numerator() * l.denominator(),
                2 * l.denominator() * h.denominator(),
            )
            .unwrap();
            for s in [l, mid, h] {
                let mut uv = corner_uv;
                uv[a] = s;
                let p = point(edited, uv);
                let proj = |axis: usize| {
                    (0..3)
                        .map(|k| (p[k] - origin[k]) * frame[axis][k])
                        .sum::<f64>()
                };
                let (x, y, z) = (proj(b), proj(c), proj(a));
                assert!(z >= -1e-10);
                assert!((x - y).abs() < 1e-9, "unequal setbacks on mitre {corner}");
                if z >= r {
                    assert!(x.abs() < 1e-9);
                } else {
                    interior_contact_band |= z > 1e-9;
                    reached_cap |= z.abs() < 1e-9;
                    assert!(x >= -1e-9 && x <= r + 1e-9);
                    let residual = if round {
                        (r - x).powi(2) + (r - z).powi(2) - r * r
                    } else {
                        x + z - r
                    };
                    assert!(residual.abs() < 1e-8, "mitre {corner}: ({x}, {y}, {z})");
                }
            }
        }
        assert!(interior_contact_band && reached_cap);
    }
}

fn case(mut seed: u64, rotation: usize, scale: i64, role: &str, round: bool, check_history: bool) {
    let mut draw = |range| {
        seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1);
        ((seed >> 32) % range) as i64
    };
    let (w, h) = (13 + draw(38u64), 11 + draw(29u64));
    let (x, y) = (draw(19u64) - 9, draw(17u64) - 8);
    let ticks = 1 + draw(6u64);
    let recipe = corpus::polygon(
        "perimeter",
        &[[x, y], [x + w, y], [x + w, y + h], [x, y + h]],
    );
    let recipe = if rotation == 0 && scale == 1 {
        recipe
    } else if rotation == 6 {
        let matrix = [[3, 0, 4], [0, 5, 0], [-4, 0, 3]].map(|row| row.map(|v| v * scale));
        solidcraft_trivariate::json::parse(&format!(r#"{{"family":"affine_image_v1","source":{recipe},"transform":{{"matrix":{matrix:?},"translation":[-55,35,15],"denominator":5}}}}"#)).unwrap()
    } else {
        corpus::placed(recipe, rotation, scale, [-11, 7, 3])
    };
    let source = interchange::build(&recipe).unwrap();
    let before = NurbsBody::from_legacy(&source).unwrap();
    let measure = |ticks| RationalMeasure {
        numerator: i128::from(ticks),
        denominator: 4,
    };
    let op = |size| {
        if round {
            EdgeOperation::Fillet { radius_mm: size }
        } else {
            EdgeOperation::Chamfer {
                setback_first_mm: size,
                setback_second_mm: size,
            }
        }
    };
    let request = |ticks| EdgeTreatmentRequest {
        operand: source.clone(),
        operation: op(measure(ticks)),
        regularity: RegularityMode::Geometric,
        approximation_override_mm: None,
        selection: EdgeTreatmentSelection {
            target: SelectionTarget::OuterCapEdges {
                lateral_faces: [2, 0, 3, 1].map(|i| {
                    design_face_name(
                        "perimeter-op",
                        "lateral",
                        Some(&format!("perimeter-edge-{i}")),
                    )
                }),
                design_face: design_face_name("perimeter-op", role, None),
            },
            include_tangent_chain: None,
        },
    };
    let edited = match treat_edges(request(ticks * scale)) {
        EdgeTreatmentOutcome::Accepted { model, report } => {
            assert_eq!(report.chains.len(), 4);
            model
        }
        EdgeTreatmentOutcome::Refused { code, details, .. } => {
            panic!("{role}: {code:?} {details:?}")
        }
    };
    let after = NurbsBody::from_json(
        edited
            .field("body")
            .expect("missing persistent cap parents"),
    )
    .unwrap();
    let ids = |body: &NurbsBody| {
        body.parents
            .iter()
            .map(|p| p.id.clone())
            .collect::<std::collections::BTreeSet<_>>()
    };
    assert_eq!(ids(&before), ids(&after));
    check_mitres(&before, &after, role, (ticks * scale) as f64 / 4., round);
    let r = (ticks * scale) as f64 / 4.;
    let pi = std::f64::consts::PI;
    // At inset d, area is (w-2d)(h-2d). The second integral subtracts
    // the four corners that a sum of independent edge losses counts twice.
    let (int_d, int_d2) = if round {
        (r * r * (1. - pi / 4.), r.powi(3) * (5. / 3. - pi / 2.))
    } else {
        (r * r / 2., r.powi(3) / 3.)
    };
    let expected =
        (8 * w * h * scale.pow(3)) as f64 - 2. * ((w + h) * scale) as f64 * int_d + 4. * int_d2;
    let (measured, min_det) = volume_oracle::integrate(&after.conforming_view().unwrap(), 20);
    assert!(
        min_det > 0. && (measured - expected).abs() < 1e-7,
        "{measured} vs {expected}"
    );
    if check_history {
        assert_eq!(audit_operand(&edited).unwrap(), after);
        match treat_edges(request(4 * 8 * scale)) {
            EdgeTreatmentOutcome::Refused {
                code,
                previous_model,
                ..
            } => {
                assert_eq!(code, RefusalCode::SizeExceedsLocalLimit);
                assert_eq!(previous_model, source);
            }
            EdgeTreatmentOutcome::Accepted { .. } => {
                panic!("setback spans the entire stock thickness")
            }
        }
    }
}

#[test]
fn both_cap_perimeters_preserve_parents_and_all_four_mitres() {
    case(31, 0, 1, "cap_end", true, true);
    case(13, 0, 1, "cap_start", false, true);
}

#[test]
fn generated_transformed_cap_perimeters() {
    for seed in 0..50 {
        case(
            1009 * seed + 17,
            (seed % 7) as usize,
            1 + (seed % 3) as i64,
            if seed % 2 == 0 {
                "cap_start"
            } else {
                "cap_end"
            },
            seed % 4 < 2,
            seed < 6,
        );
    }
}
