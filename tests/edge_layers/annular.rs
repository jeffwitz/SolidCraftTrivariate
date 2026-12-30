//! Coaxial trims on a sharp annular body. The construction below does
//! not use the design-history planner, the production knot map or STEP.
use super::*;
use solidcraft_trivariate::{
    edge_layers::{fit_separated, FinishSet},
    exact::bezier::Q,
    incidence::Orientation,
    json::Json,
    nurbs_body::DesignBoundaryRegion,
    nurbs_interface::{BoundaryRegion, VolumeInterface},
    nurbs_volume::WideNurbsVolume,
    section_patches::solidcraft_columns::Construction,
};
fn ring(r: i128, b: i128, h: i128, station: i128) -> WideNurbsBody {
    let mut parents = vec![];
    let mut interfaces = vec![];
    let mut boundary_regions = vec![];
    let unit = [Ratio::zero(), Ratio::one()];
    let face = |i: usize, axis, upper| BoundaryRegion {
        parent_id: i.to_string(),
        axis,
        upper,
        domain: [unit; 2],
    };
    let link = |i, j, axis| VolumeInterface {
        first: face(i, axis, true),
        second: face(j, axis, false),
        orientation: Orientation {
            swap: false,
            flip_first: false,
            flip_second: false,
        },
    };
    for (layer, z) in [[0, station], [station, h]].into_iter().enumerate() {
        for quadrant in 0..4 {
            let i = layer * 4 + quadrant;
            let mut controls = vec![];
            for a in [r, b] {
                for [mut x, mut y, w] in [[a, 0, 1], [a, a, 1], [0, 2 * a, 2]] {
                    for _ in 0..quadrant {
                        (x, y) = (-y, x);
                    }
                    for k in z {
                        controls.push([x, y, w * k, w]);
                    }
                }
            }
            parents.push(WideNurbsVolume {
                id: i.to_string(),
                degrees: [1, 2, 1],
                shape: [2, 3, 2],
                controls,
                knots: [1, 2, 1].map(|d| unit.into_iter().flat_map(|x| vec![x; d + 1]).collect()),
            });
            interfaces.push(link(i, 4 * layer + (quadrant + 1) % 4, 1));
            if layer == 0 {
                interfaces.push(link(i, i + 4, 2));
            }
            for (axis, upper) in [(0, false), (0, true), (2, layer == 1)] {
                boundary_regions.push(DesignBoundaryRegion {
                    region: face(i, axis, upper),
                    feature: format!("face-{axis}-{upper}"),
                    lineage: Json::String(quadrant.to_string()),
                    metadata: Json::Object(Default::default()),
                });
            }
        }
    }
    WideNurbsBody {
        parents,
        boundary_regions,
        interfaces,
        embedded_edges: vec![],
    }
}
fn selection(b: &WideNurbsBody, r: i128, h: i128) -> Vec<Edge> {
    let s = SharpView::from_body(b, 128).unwrap();
    let q = |x: i128| Q::from_integer(x.into());
    let edges = s
        .turns
        .keys()
        .filter(|e| {
            e.iter().all(|&v| {
                let p = &s.points[v];
                p[2] == q(h) && &p[0] * &p[0] + &p[1] * &p[1] == q(r * r)
            })
        })
        .copied()
        .collect::<Vec<_>>();
    assert_eq!(edges.len(), 4);
    edges
}

#[test]
fn mixed_rims_on_parallel_generators() {
    use std::f64::consts::PI;
    let mut seed = 0x6ab93c2u64;
    let mut draw = || {
        seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1);
        i128::from(seed >> 32)
    };
    for i in 0..50 {
        let r = 9 + draw() % 8;
        let outer = r + 18 + draw() % 10;
        let h = 24 + draw() % 9;
        let radius = 1 + draw() % 3;
        let bevel = 1 + draw() % 2;
        let src = ring(r, outer, h, radius);
        let round = selection(&src, r, 0);
        let trim = selection(&src, outer, 0);
        let scale = 1 + draw() % 6;
        let b = moved(src, scale, draw() % 200 - 100, i % 3);
        let old = b.clone();
        let sets = [
            FinishSet {
                kind: Finish::Round,
                size: Ratio::new(radius * scale, 1).unwrap(),
                edges: &round,
            },
            FinishSet {
                kind: Finish::Bevel,
                size: Ratio::new(bevel * scale, 1).unwrap(),
                edges: &trim,
            },
        ];
        let f = fit_separated(&b, &sets, 1024).unwrap();
        assert_eq!(old, b);
        assert!(f.singular_vertices.is_empty());
        // Integrate the removed section against 2 pi x. The inside
        // moment adds to rA while the outside moment subtracts from RA.
        let (d, e) = (radius as f64, bevel as f64);
        let inside = r as f64 * d * d * (1. - PI / 4.) + d.powi(3) * (5. / 6. - PI / 4.);
        let outside = outer as f64 * e * e / 2. - e.powi(3) / 6.;
        let expected = PI
            * (scale as f64).powi(3)
            * (((outer * outer - r * r) * h) as f64 - 2. * (inside + outside));
        let volume = measured(&f.body);
        assert!(
            (volume / expected - 1.).abs() < 1e-8,
            "{i} {volume} {expected}"
        );
    }
}

#[test]
fn clearance_and_atomicity() {
    let b = ring(9, 14, 20, 1);
    let old = b.clone();
    let small = selection(&b, 9, 0);
    let large = selection(&b, 14, 0);
    let a = FinishSet {
        kind: Finish::Round,
        size: Ratio::new(2, 1).unwrap(),
        edges: &small,
    };
    let c = FinishSet {
        kind: Finish::Bevel,
        size: a.size,
        edges: &large,
    };
    assert!(fit_separated(&b, &[a, c], 128)
        .unwrap_err()
        .contains("ordered"));
    assert!(fit_separated(&b, &[a, a], 128)
        .unwrap_err()
        .contains("duplicate"));
    assert_eq!(b, old);
}

#[test]
fn staggered_contact_stations_keep_three_edits_and_both_depths() {
    use std::f64::consts::PI;
    let moment = |r: f64, d: f64| r * d * d * (1. - PI / 4.) + d.powi(3) * (5. / 6. - PI / 4.);
    let mut volume = 100. * 80. * 20.;
    for (r, outer, depth) in [(4., 9., 6.), (5., 10., 7.)] {
        volume -= PI * (r * r * (20. - depth) + outer * outer * depth);
        // Two convex removals and a concave shoulder which adds material.
        volume -= 2. * PI * (moment(outer, 0.75) + r / 2. + 1. / 6. - moment(outer, -0.5));
    }
    for (script, scale) in [
        (
            include_str!("../regressions/edge_layers/stepped_circular_contacts.export.json"),
            1_f64,
        ),
        (
            include_str!("../regressions/edge_layers/stepped_circular_contacts_pose.export.json"),
            2_f64,
        ),
    ] {
        let design = parse(script).unwrap();
        let before = design.clone();
        let placed = Construction::plan(&design).unwrap().place().unwrap();
        assert_eq!(before, design);
        placed.body.validate_interface_orientation().unwrap();
        placed.body.validate_structure().unwrap();
        for feature in ["feature-6", "feature-7", "feature-8"] {
            assert!(placed.body.boundary_regions.iter().any(|r| r
                .lineage
                .field("operation_id")
                .and_then(|op| op.text())
                == Ok(feature)));
        }
        let measured = measured(&placed.body);
        assert!(
            (measured / volume / scale.powi(3) - 1.).abs() < 1e-8,
            "{measured} vs {volume} at {scale}"
        );
    }
}
