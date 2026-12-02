use super::check;
use crate::{
    constraint_system::Ratio,
    edge_ops::{EdgeOperation, RationalMeasure, RefusalCode},
    exact::{bezier::Q, frame::Point3},
    json::{object, Json},
    nurbs_body::{DesignBoundaryRegion, NurbsBody},
    nurbs_fold_edit::{edit_canonical_fold, EditedFold},
    nurbs_interface::BoundaryRegion,
    nurbs_volume::NurbsVolume,
};
use num_traits::{One, Zero};

fn q(n: i64, d: i64) -> Q {
    Q::new(n.into(), d.into())
}

fn source_fold() -> NurbsVolume {
    let inner = [[0, 2], [-1, 1], [-2, 0]];
    let outer = [[1, 0], [0, 0], [0, -1]];
    let mut controls = Vec::new();
    for u in 0..3 {
        for v in 0..2 {
            for z in [0, 3] {
                let p = if v == 0 { inner[u] } else { outer[u] };
                controls.push([q(p[0], 1), q(p[1], 1), q(z, 1), Q::one()]);
            }
        }
    }
    let linear = vec![Ratio::zero(), Ratio::zero(), Ratio::one(), Ratio::one()];
    NurbsVolume::from_exact(
        "folded-source".into(),
        [1, 1, 1],
        [
            vec![
                Ratio::zero(),
                Ratio::zero(),
                Ratio::one(),
                Ratio::new(2, 1).unwrap(),
                Ratio::new(2, 1).unwrap(),
            ],
            linear.clone(),
            linear,
        ],
        [3, 2, 2],
        &controls,
    )
    .unwrap()
}

fn cube(lower: Point3, upper: Point3) -> NurbsVolume {
    let mut controls = Vec::new();
    for i in 0..2 {
        for j in 0..2 {
            for k in 0..2 {
                let at = [i, j, k];
                controls.push(std::array::from_fn(|axis| {
                    if axis == 3 {
                        Q::one()
                    } else if at[axis] == 0 {
                        lower[axis].clone()
                    } else {
                        upper[axis].clone()
                    }
                }));
            }
        }
    }
    NurbsVolume::from_exact(
        "independent-obstacle".into(),
        [1, 1, 1],
        std::array::from_fn(|_| vec![Ratio::zero(), Ratio::zero(), Ratio::one(), Ratio::one()]),
        [2, 2, 2],
        &controls,
    )
    .unwrap()
}

fn candidate(edit: &EditedFold, obstacle: NurbsVolume) -> NurbsBody {
    let parents = vec![edit.parent.clone(), obstacle];
    let mut boundary_regions = Vec::new();
    for parent in &parents {
        for axis in 0..3 {
            for upper in [false, true] {
                boundary_regions.push(DesignBoundaryRegion {
                    region: BoundaryRegion::whole(parent, axis, upper).unwrap(),
                    feature: format!("{}:{axis}:{upper}", parent.id),
                    lineage: Json::Null,
                    metadata: object([]),
                });
            }
        }
    }
    let body = NurbsBody {
        parents,
        interfaces: Vec::new(),
        boundary_regions,
        embedded_edges: Vec::new(),
    };
    // Structural consistency alone does not establish material separation.
    body.validate_structure().unwrap();
    body
}

#[test]
fn independent_obstacle_inside_added_material_is_refused_after_a_valid_local_edit() {
    let source = source_fold();
    // The old two spans are in y>=0 and x<=0 respectively. A box strictly
    // inside x>0,y<0 is therefore disjoint from the complete source material.
    for cell in source.extract_bezier().unwrap() {
        assert!(
            cell.block.controls.iter().all(|h| h[1] >= 0)
                || cell.block.controls.iter().all(|h| h[0] <= 0)
        );
    }
    let radius = q(1, 100);
    let edit = edit_canonical_fold(
        &source,
        EdgeOperation::Fillet {
            radius_mm: RationalMeasure {
                numerator: 1,
                denominator: 100,
            },
        },
    )
    .unwrap();
    assert!(edit.material_added);
    assert_eq!(edit.corner, [Q::zero(), Q::zero(), Q::zero()]);
    assert_eq!(
        edit.contacts,
        [
            [radius.clone(), Q::zero(), Q::zero()],
            [Q::zero(), -&radius, Q::zero()]
        ]
    );

    let lower = [&radius / q(12, 1), -&radius / q(6, 1), q(1, 1)];
    let upper = [&radius / q(6, 1), -&radius / q(12, 1), q(2, 1)];
    assert!(lower[0] > Q::zero() && upper[1] < Q::zero() && &upper[0] - &lower[1] < radius);
    assert!(lower[2] > Q::zero() && upper[2] < edit.edge_height);
    // The whole footprint is outside the circle, not merely inside the
    // conservative triangle: its closest point to (r,-r) is still farther
    // than r. Thus this witness penetrates material that is actually added.
    let center = edit.circle_center.as_ref().unwrap();
    let closest: [Q; 2] = std::array::from_fn(|a| {
        center[a]
            .clone()
            .max(lower[a].clone())
            .min(upper[a].clone())
    });
    let distance2: Q = (0..2)
        .map(|a| (&closest[a] - &center[a]) * (&closest[a] - &center[a]))
        .sum();
    assert!(distance2 > &radius * &radius);
    let blocked = candidate(&edit, cube(lower.clone(), upper.clone()));
    let unchanged = blocked.clone();
    let error = check(&blocked, &edit).unwrap_err();
    assert_eq!(error.code, RefusalCode::InteractionWithFeature);
    assert_eq!(blocked, unchanged);

    // Axial endpoint equality is a new physical contact with the added
    // material, despite disjoint volume interiors. It has no declared N2
    // interface and must not escape through the axial separation shortcut.
    for (low, high) in [
        (q(-1, 1), Q::zero()),
        (edit.edge_height.clone(), &edit.edge_height + q(1, 1)),
    ] {
        let touching = candidate(
            &edit,
            cube(
                [lower[0].clone(), lower[1].clone(), low],
                [upper[0].clone(), upper[1].clone(), high],
            ),
        );
        let saved = touching.clone();
        assert_eq!(
            check(&touching, &edit).unwrap_err().code,
            RefusalCode::InteractionWithFeature
        );
        assert_eq!(touching, saved);
    }
    let below = cube(
        [lower[0].clone(), lower[1].clone(), q(-2, 1)],
        [upper[0].clone(), upper[1].clone(), q(-1, 1)],
    );
    assert!(check(&candidate(&edit, below), &edit).is_ok());

    // The same positive-volume obstacle can be separated either in the
    // section or along the extrusion direction. Neither case alters r.
    let outside = cube(
        [q(2, 1) * &radius, -q(3, 1) * &radius, q(1, 1)],
        [q(3, 1) * &radius, -q(2, 1) * &radius, q(2, 1)],
    );
    assert!(check(&candidate(&edit, outside), &edit).is_ok());
    let above = cube(
        [lower[0].clone(), lower[1].clone(), q(4, 1)],
        [upper[0].clone(), upper[1].clone(), q(5, 1)],
    );
    assert!(check(&candidate(&edit, above), &edit).is_ok());
}
