//! Minimal body whose exterior contains one rational straight edge and two
//! neighboring subedges with different parameterizations.

use num_rational::BigRational as Q;
use num_traits::Zero;
use solidcraft_trivariate::{
    constraint_system::Ratio,
    incidence::Orientation,
    nurbs_body::{DesignBoundaryRegion, NurbsBody},
    nurbs_interface::{BoundaryRegion, VolumeInterface},
    nurbs_volume::NurbsVolume,
};

fn r(n: i128, d: i128) -> Ratio {
    Ratio::new(n, d).unwrap()
}

fn whole(parent: &NurbsVolume, axis: usize, upper: bool) -> BoundaryRegion {
    BoundaryRegion::whole(parent, axis, upper).unwrap()
}

fn region(
    parent: &NurbsVolume,
    axis: usize,
    upper: bool,
    domain: [[Ratio; 2]; 2],
) -> BoundaryRegion {
    BoundaryRegion {
        parent_id: parent.id.clone(),
        axis,
        upper,
        domain,
    }
}

/// Tensor product of an affine x/z map and one rational quadratic y map.
/// Each y control is (homogeneous y, weight). The coordinates describe the
/// same geometric cuboid while allowing a non-affine parameter along y.
fn slab(id: &str, x: [i64; 2], y: [(i64, i64); 3]) -> NurbsVolume {
    let mut controls = Vec::new();
    for i in 0..2 {
        for (yh, weight) in y {
            for k in 0..2 {
                let xx = x[i] * weight;
                let zz = k as i64 * weight;
                controls.push([xx, yh, zz, weight]);
            }
        }
    }
    NurbsVolume {
        id: id.into(),
        degrees: [1, 2, 1],
        knots: [
            vec![r(0, 1), r(0, 1), r(1, 1), r(1, 1)],
            vec![r(0, 1), r(0, 1), r(0, 1), r(1, 1), r(1, 1), r(1, 1)],
            vec![r(0, 1), r(0, 1), r(1, 1), r(1, 1)],
        ],
        shape: [2, 3, 2],
        controls,
    }
}

fn edge_points(parent: &NurbsVolume, x_index: usize) -> Vec<[Q; 3]> {
    (0..3)
        .map(|j| {
            let h = parent.controls[(x_index * parent.shape[1] + j) * parent.shape[2]];
            assert!(h[3] > 0);
            std::array::from_fn(|axis| Q::new(h[axis].into(), h[3].into()))
        })
        .collect()
}

fn assert_vertical_line(points: &[[Q; 3]], y0: i64, y1: i64) {
    assert_eq!(points.first().unwrap()[0], Q::from_integer(1.into()));
    assert_eq!(points.last().unwrap()[0], Q::from_integer(1.into()));
    assert!(points.iter().all(|p| p[2].is_zero()));
    let ys: Vec<_> = points.iter().map(|p| p[1].clone()).collect();
    assert_eq!(ys.first(), Some(&Q::from_integer(y0.into())));
    assert_eq!(ys.last(), Some(&Q::from_integer(y1.into())));
    assert!(ys.windows(2).all(|pair| pair[0] <= pair[1]));
}

fn body_with_rational_t_junction() -> NurbsBody {
    // The full y curve has geometric controls at 0, 1, 2 with weights 1, 2,
    // 1. Its midpoint is exactly y=1, but its parameterization is nonlinear.
    let left = slab("left", [0, 1], [(0, 1), (2, 2), (2, 1)]);

    // Exact de Casteljau restrictions of the left curve to [0, 1/2] and
    // [1/2, 1], represented independently on [0, 1].
    let lower = slab("lower", [1, 2], [(0, 2), (2, 3), (3, 3)]);
    let upper = slab("upper", [1, 2], [(3, 3), (4, 3), (4, 2)]);
    let left_edge = edge_points(&left, 1);
    let lower_edge = edge_points(&lower, 0);
    let upper_edge = edge_points(&upper, 0);
    assert_vertical_line(&left_edge, 0, 2);
    assert_vertical_line(&lower_edge, 0, 1);
    assert_vertical_line(&upper_edge, 1, 2);
    assert_eq!(lower_edge.last().unwrap(), upper_edge.first().unwrap());
    assert_ne!(left.controls[6][3], left.controls[8][3]);
    let parents = vec![left.clone(), lower.clone(), upper.clone()];

    let identity = Orientation {
        swap: false,
        flip_first: false,
        flip_second: false,
    };
    let interfaces = vec![
        VolumeInterface {
            first: region(&left, 0, true, [[r(0, 1), r(1, 2)], [r(0, 1), r(1, 1)]]),
            second: whole(&lower, 0, false),
            orientation: identity,
        },
        VolumeInterface {
            first: region(&left, 0, true, [[r(1, 2), r(1, 1)], [r(0, 1), r(1, 1)]]),
            second: whole(&upper, 0, false),
            orientation: identity,
        },
        VolumeInterface {
            first: whole(&lower, 1, true),
            second: whole(&upper, 1, false),
            orientation: identity,
        },
    ];

    let mut boundary_regions = Vec::new();
    for parent in &parents {
        for axis in 0..3 {
            for upper_side in [false, true] {
                let is_interface = match (parent.id.as_str(), axis, upper_side) {
                    ("left", 0, true)
                    | ("lower", 0, false)
                    | ("upper", 0, false)
                    | ("lower", 1, true)
                    | ("upper", 1, false) => true,
                    _ => false,
                };
                if is_interface {
                    continue;
                }
                let region = whole(parent, axis, upper_side);
                let feature = format!("{}:{axis}:{upper_side}", parent.id);
                boundary_regions.push(DesignBoundaryRegion {
                    region,
                    feature: feature.clone(),
                    lineage: solidcraft_trivariate::json::object([(
                        "entity_id",
                        solidcraft_trivariate::json::Json::String(feature),
                    )]),
                    metadata: solidcraft_trivariate::json::object([]),
                });
            }
        }
    }

    NurbsBody {
        parents,
        interfaces,
        boundary_regions,
        embedded_edges: Vec::new(),
    }
}

#[test]
#[ignore = "reproduced defect until the STEP sewing correction is integrated"]
fn rational_non_affine_straight_t_junction_exports_closed_shell() {
    let body = body_with_rational_t_junction();
    body.validate_structure().unwrap();
    let source = body.clone();

    let step = body.export_step_split_edges().unwrap();

    assert!(step.contains("MANIFOLD_SOLID_BREP"));
    assert_eq!(
        body, source,
        "export must not edit persistent NURBS parents"
    );
}

fn one_parent_body(parent: NurbsVolume) -> NurbsBody {
    let mut boundary_regions = Vec::new();
    for axis in 0..3 {
        for upper in [false, true] {
            let region = whole(&parent, axis, upper);
            let feature = format!("{}:{axis}:{upper}", parent.id);
            boundary_regions.push(DesignBoundaryRegion {
                region,
                feature: feature.clone(),
                lineage: solidcraft_trivariate::json::object([(
                    "entity_id",
                    solidcraft_trivariate::json::Json::String(feature),
                )]),
                metadata: solidcraft_trivariate::json::object([]),
            });
        }
    }
    NurbsBody {
        parents: vec![parent],
        interfaces: Vec::new(),
        boundary_regions,
        embedded_edges: Vec::new(),
    }
}

fn rational_curve_body(backtracking: bool) -> NurbsBody {
    let y = if backtracking {
        [(0, 1), (2, 1), (1, 1)]
    } else {
        [(0, 1), (2, 2), (2, 1)]
    };
    let mut parent = slab("curve", [0, 1], y);
    if !backtracking {
        // Add an exact half-unit transverse control displacement at the
        // middle parameter. The resulting boundary curve is genuinely
        // curved while the volume map remains triangular with dx/du = 1.
        for i in 0..2 {
            for k in 0..2 {
                let index = (i * parent.shape[1] + 1) * parent.shape[2] + k;
                parent.controls[index][0] += parent.controls[index][3] / 2;
            }
        }
    }
    one_parent_body(parent)
}

#[test]
fn curved_boundary_edge_is_kept_as_a_spline() {
    let body = rational_curve_body(false);
    body.validate_structure().unwrap();
    let source = body.clone();

    let step = body.export_step_split_edges().unwrap();

    assert!(
        step.matches("B_SPLINE_CURVE(2,").count() >= 4,
        "curved boundary edges must remain degree-two STEP curves"
    );
    assert_eq!(body, source, "export must preserve the curved NURBS parent");
}

#[test]
fn collinear_backtracking_boundary_is_not_linearized() {
    let body = rational_curve_body(true);
    body.validate_structure().unwrap();
    let source = body.clone();

    let result = body.export_step_split_edges();

    if let Ok(step) = result {
        assert!(
            step.matches("B_SPLINE_CURVE(2,").count() >= 4,
            "backtracking boundary edges must not be collapsed to lines"
        );
    }
    assert_eq!(body, source, "export must preserve the backtracking parent");
}

#[test]
fn one_quantum_off_interface_vertex_is_refused_exactly() {
    let mut body = body_with_rational_t_junction();
    let lower = body.parents.iter_mut().find(|p| p.id == "lower").unwrap();
    for h in &mut lower.controls {
        for component in h {
            *component *= 1_000_000;
        }
    }
    lower.controls[0][0] += 1;
    let source = body.clone();

    assert!(body.validate_structure().is_err());
    assert_eq!(body, source, "the exact interface check mutated the body");
}

fn wedge(id: &str, a: [i64; 2], b: [i64; 2]) -> NurbsVolume {
    let mut controls = Vec::new();
    for i in 0..2 {
        for j in 0..2 {
            for k in 0..2 {
                controls.push([
                    i as i64 * a[0] + j as i64 * b[0],
                    i as i64 * a[1] + j as i64 * b[1],
                    k as i64,
                    1,
                ]);
            }
        }
    }
    NurbsVolume {
        id: id.into(),
        degrees: [1; 3],
        knots: [
            vec![r(0, 1), r(0, 1), r(1, 1), r(1, 1)],
            vec![r(0, 1), r(0, 1), r(1, 1), r(1, 1)],
            vec![r(0, 1), r(0, 1), r(1, 1), r(1, 1)],
        ],
        shape: [2; 3],
        controls,
    }
}

#[test]
fn three_faces_on_one_exact_edge_remain_nonmanifold() {
    let body = NurbsBody {
        parents: vec![
            wedge("wedge-a", [1, 0], [1, 1]),
            wedge("wedge-b", [-1, 1], [-1, 0]),
            wedge("wedge-c", [-1, -1], [0, -1]),
        ],
        interfaces: Vec::new(),
        boundary_regions: Vec::new(),
        embedded_edges: Vec::new(),
    };
    let mut body = body;
    for parent in &body.parents {
        for axis in 0..3 {
            for upper in [false, true] {
                let region = whole(parent, axis, upper);
                let feature = format!("{}:{axis}:{upper}", parent.id);
                body.boundary_regions.push(DesignBoundaryRegion {
                    region,
                    feature: feature.clone(),
                    lineage: solidcraft_trivariate::json::object([(
                        "entity_id",
                        solidcraft_trivariate::json::Json::String(feature),
                    )]),
                    metadata: solidcraft_trivariate::json::object([]),
                });
            }
        }
    }
    body.validate_structure().unwrap();
    let source = body.clone();

    let error = body.export_step_split_edges().unwrap_err();

    assert!(error.contains("nonmanifold"), "unexpected refusal: {error}");
    assert_eq!(body, source, "nonmanifold refusal must be atomic");
}
