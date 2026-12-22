//! Minimal body whose exterior contains one rational straight edge and two
//! neighboring subedges with different parameterizations.

use num_bigint::BigInt;
use num_integer::Integer;
use num_rational::BigRational as Q;
use num_traits::{ToPrimitive, Zero};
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

fn slab_rational(id: &str, x: [i64; 2], y: [[Q; 2]; 3]) -> NurbsVolume {
    let scale = y
        .iter()
        .flat_map(|point| point.iter())
        .fold(1.into(), |scale: BigInt, value| scale.lcm(value.denom()));
    let mut controls = Vec::new();
    for i in 0..2 {
        for point in &y {
            let weight = (&scale / point[1].denom()) * point[1].numer();
            let yh = (&scale / point[0].denom()) * point[0].numer();
            let weight = weight.to_i64().unwrap();
            let yh = yh.to_i64().unwrap();
            for k in 0..2 {
                controls.push([x[i] * weight, yh, k as i64 * weight, weight]);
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

fn split_curve_half(curve: [[Q; 2]; 3]) -> ([[Q; 2]; 3], [[Q; 2]; 3]) {
    let midpoint = |a: &[Q; 2], b: &[Q; 2]| {
        [
            (&a[0] + &b[0]) / BigInt::from(2),
            (&a[1] + &b[1]) / BigInt::from(2),
        ]
    };
    let first = midpoint(&curve[0], &curve[1]);
    let second = midpoint(&curve[1], &curve[2]);
    let center = midpoint(&first, &second);
    (
        [curve[0].clone(), first, center.clone()],
        [center, second, curve[2].clone()],
    )
}

fn rational_line_subspans(count: usize) -> Vec<(Q, Q, [[Q; 2]; 3])> {
    assert!(count > 0);
    let mut remaining = [
        [Q::zero(), Q::from_integer(1.into())],
        [Q::from_integer(2.into()), Q::from_integer(2.into())],
        [Q::from_integer(2.into()), Q::from_integer(1.into())],
    ];
    let mut start = Q::zero();
    let end = Q::from_integer(1.into());
    let mut spans = Vec::with_capacity(count);
    while spans.len() + 1 < count {
        let (first, rest) = split_curve_half(remaining);
        let midpoint = (&start + &end) / BigInt::from(2);
        spans.push((start, midpoint.clone(), first));
        start = midpoint;
        remaining = rest;
    }
    spans.push((start, end, remaining));
    spans
}

fn body_with_foreign_vertices(segment_count: usize) -> NurbsBody {
    // The full y curve has geometric controls at 0, 1, 2 with weights 1, 2,
    // 1. Its midpoint is exactly y=1, but its parameterization is nonlinear.
    let left = slab("left", [0, 1], [(0, 1), (2, 2), (2, 1)]);
    let spans = rational_line_subspans(segment_count);
    let right: Vec<_> = spans
        .iter()
        .enumerate()
        .map(|(index, (_, _, controls))| {
            slab_rational(&format!("right-{index}"), [1, 2], controls.clone())
        })
        .collect();
    assert_ne!(left.controls[6][3], left.controls[8][3]);
    let parents: Vec<_> = std::iter::once(left.clone())
        .chain(right.iter().cloned())
        .collect();

    let identity = Orientation {
        swap: false,
        flip_first: false,
        flip_second: false,
    };
    let mut interfaces = Vec::new();
    for (index, ((start, end, _), segment)) in spans.iter().zip(&right).enumerate() {
        interfaces.push(VolumeInterface {
            first: region(
                &left,
                0,
                true,
                [[ratio(start), ratio(end)], [r(0, 1), r(1, 1)]],
            ),
            second: whole(segment, 0, false),
            orientation: identity,
        });
        if let Some(next) = right.get(index + 1) {
            interfaces.push(VolumeInterface {
                first: whole(segment, 1, true),
                second: whole(next, 1, false),
                orientation: identity,
            });
        }
    }

    let mut boundary_regions = Vec::new();
    for (parent_index, parent) in parents.iter().enumerate() {
        for axis in 0..3 {
            for upper_side in [false, true] {
                let is_left_interface = parent_index == 0 && axis == 0 && upper_side;
                let is_right_interface = parent_index > 0 && axis == 0 && !upper_side;
                let is_segment_interface = axis == 1
                    && parent_index > 0
                    && ((parent_index > 1 && !upper_side)
                        || (parent_index < parents.len() - 1 && upper_side));
                let is_interface = is_left_interface || is_right_interface || is_segment_interface;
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

fn ratio(value: &Q) -> Ratio {
    Ratio::new(
        value.numer().to_i128().unwrap(),
        value.denom().to_i128().unwrap(),
    )
    .unwrap()
}

fn body_with_rational_t_junction() -> NurbsBody {
    body_with_foreign_vertices(2)
}

#[test]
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

#[test]
fn rational_straight_sewing_is_independent_of_parent_and_face_order() {
    let body = body_with_foreign_vertices(1);
    body.validate_structure().unwrap();
    let source = body.clone();
    let step = body.export_step_split_edges().unwrap();
    assert_eq!(body, source, "export changed the source body");
    let mut permuted = body;
    permuted.parents.reverse();
    permuted.interfaces.reverse();
    permuted.boundary_regions.reverse();
    permuted.validate_structure().unwrap();
    let permuted_source = permuted.clone();
    let permuted_step = permuted.export_step_split_edges().unwrap();
    assert_eq!(
        permuted, permuted_source,
        "export changed the permuted body"
    );

    for candidate in [&step, &permuted_step] {
        assert!(candidate.contains("CLOSED_SHELL("));
        assert!(candidate.contains("MANIFOLD_SOLID_BREP"));
    }
    assert_eq!(
        step.matches("ADVANCED_FACE(").count(),
        permuted_step.matches("ADVANCED_FACE(").count(),
        "face traversal order changed the shell face count"
    );
    assert_eq!(
        step.matches("EDGE_CURVE(").count(),
        permuted_step.matches("EDGE_CURVE(").count(),
        "parent traversal order changed the sewn edge count"
    );
}

#[test]
fn rational_straight_edge_sews_with_two_or_three_foreign_vertices() {
    for segment_count in [3, 4] {
        let body = body_with_foreign_vertices(segment_count);
        body.validate_structure().unwrap();
        let source = body.clone();

        let step = body.export_step_split_edges().unwrap();

        assert!(step.contains("MANIFOLD_SOLID_BREP"));
        assert_eq!(body, source, "export must preserve persistent parents");
    }
}

#[test]
fn rational_t_junction_fixtures_with_multiple_vertices_are_valid_bodies() {
    for segment_count in [3, 4] {
        body_with_foreign_vertices(segment_count)
            .validate_structure()
            .unwrap();
    }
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
    let lower = body.parents.iter_mut().find(|p| p.id == "right-0").unwrap();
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

#[test]
fn curved_interface_trace_sews_across_unequal_patch_knot_partitions() {
    // All transforms preserve orientation. The second parent optionally
    // reverses both tangent axes, or rotates them by a quarter turn.
    let mut state = 0x7d1b_0f4du32;
    for index in 0..50usize {
        state = state.wrapping_mul(1664525).wrapping_add(1013904223);
        let knot = r(i128::from(1 + state % 30), 32);
        let scale = i64::from(1 + (state >> 5) % 4);
        let offset = i64::from((state >> 12) % 27) - 13;
        let make = |id, range| {
            let mut p = slab(id, range, [(0, 1), (2, 2), (2, 1)]);
            for (i, h) in p.controls.iter_mut().enumerate() {
                if i / 2 % 3 == 1 {
                    h[2] += h[3];
                }
                let [x, y, z, w] = *h;
                let mut coords = [x, y, z];
                coords.rotate_left(index % 3);
                *h = [
                    coords[0] * scale + offset * w,
                    coords[1] * scale,
                    coords[2] * scale - offset * w,
                    w,
                ];
            }
            p
        };
        let left = make("left", [0, 1]);
        let source = make("right", [1, 2]);
        let rotate = index % 3 == 1;
        let reverse = index % 3 == 2;
        let mut right = source.clone();
        if rotate {
            right.degrees.swap(1, 2);
            right.knots.swap(1, 2);
            right.shape.swap(1, 2);
        }
        let [_, ny, nz] = right.shape;
        for i in 0..2 {
            for j in 0..ny {
                for k in 0..nz {
                    let (u, v) = if rotate {
                        (k, ny - 1 - j)
                    } else if reverse {
                        (ny - 1 - j, nz - 1 - k)
                    } else {
                        (j, k)
                    };
                    right.controls[(i * ny + j) * nz + k] = source.controls[(i * 3 + u) * 2 + v];
                }
            }
        }
        let axis = if rotate { 2 } else { 1 };
        let right = right.insert_knot(axis, knot, right.degrees[axis]).unwrap();
        let link = VolumeInterface {
            first: whole(&left, 0, true),
            second: whole(&right, 0, false),
            orientation: Orientation {
                swap: rotate,
                flip_first: reverse,
                flip_second: rotate || reverse,
            },
        };
        let mut body = one_parent_body(left);
        let mut neighbour = one_parent_body(right);
        body.boundary_regions.retain(|d| d.region != link.first);
        neighbour
            .boundary_regions
            .retain(|d| d.region != link.second);
        body.parents.extend(neighbour.parents);
        body.interfaces.push(link);
        body.boundary_regions.extend(neighbour.boundary_regions);
        body.validate_structure().unwrap();
        let original = body.to_json();
        body.export_step_split_edges().unwrap();
        assert_eq!(body.to_json(), original);
    }
}

#[path = "regressions/affine_step_rails.rs"]
mod affine_step_rails;
