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
    ];

    let mut boundary_regions = Vec::new();
    for parent in &parents {
        for axis in 0..3 {
            for upper_side in [false, true] {
                let is_interface = match (parent.id.as_str(), axis, upper_side) {
                    ("left", 0, true) | ("lower", 0, false) | ("upper", 0, false) => true,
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
