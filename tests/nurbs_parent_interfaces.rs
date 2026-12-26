use num_rational::BigRational as Q;
use num_traits::ToPrimitive;
use solidcraft_trivariate::{
    constraint_system::Ratio,
    incidence::Orientation,
    json::{object, Json},
    nurbs_interface::{BoundaryRegion, InterfaceError, VolumeInterface},
    nurbs_volume::NurbsVolume,
};

const IDENTITY: Orientation = Orientation {
    swap: false,
    flip_first: false,
    flip_second: false,
};

fn r(n: i128, d: i128) -> Ratio {
    Ratio::new(n, d).unwrap()
}

fn q(value: Ratio) -> Q {
    Q::new(value.numerator().into(), value.denominator().into())
}

fn in_domain(domain: [Ratio; 2], fraction: Ratio) -> Ratio {
    let value = q(domain[0]) + (q(domain[1]) - q(domain[0])) * q(fraction);
    r(
        value.numer().to_i128().unwrap(),
        value.denom().to_i128().unwrap(),
    )
}

fn domain(parent: &NurbsVolume, axis: usize) -> [Ratio; 2] {
    [
        parent.knots[axis][parent.degrees[axis]],
        parent.knots[axis][parent.shape[axis]],
    ]
}

fn tangent_axes(normal: usize) -> [usize; 2] {
    let result: Vec<_> = (0..3).filter(|&axis| axis != normal).collect();
    [result[0], result[1]]
}

/// Independent control construction: both volumes extrude the same rational
/// tensor sheet, but with arbitrary parameter-axis names, ranges and order.
fn parent(
    id: &str,
    normal: usize,
    orientation: Orientation,
    side: i64,
    degrees: [usize; 2],
    seed: usize,
) -> NurbsVolume {
    let tangents = tangent_axes(normal);
    let mut p = [1; 3];
    for (canonical, &degree) in degrees.iter().enumerate() {
        let local = if orientation.swap {
            1 - canonical
        } else {
            canonical
        };
        p[tangents[local]] = degree;
    }
    let ranges = [[r(-2, 1), r(3, 1)], [r(2, 1), r(8, 1)], [r(-1, 1), r(3, 1)]];
    let knots = std::array::from_fn(|axis| {
        [
            vec![ranges[axis][0]; p[axis] + 1],
            vec![ranges[axis][1]; p[axis] + 1],
        ]
        .concat()
    });
    let mut controls = Vec::new();
    for i in 0..=p[0] {
        for j in 0..=p[1] {
            for k in 0..=p[2] {
                let at = [i, j, k];
                let canonical: [i64; 2] = std::array::from_fn(|axis| {
                    let local = if orientation.swap { 1 - axis } else { axis };
                    let index = at[tangents[local]];
                    let flip = if axis == 0 {
                        orientation.flip_first
                    } else {
                        orientation.flip_second
                    };
                    (if flip { degrees[axis] - index } else { index }) as i64
                });
                let [s, t] = canonical;
                let w = 3 + ((s + 2 * t + seed as i64) % 4);
                let scale = (degrees[0] * degrees[1]) as i64;
                controls.push([
                    (side + at[normal] as i64) * scale * w,
                    s * degrees[1] as i64 * w,
                    t * degrees[0] as i64 * w,
                    scale * w,
                ]);
            }
        }
    }
    NurbsVolume {
        id: id.into(),
        degrees: p,
        knots,
        shape: p.map(|p| p + 1),
        controls,
    }
}

fn face_pair(
    left: &NurbsVolume,
    right: &NurbsVolume,
    right_normal: usize,
    orientation: Orientation,
) -> VolumeInterface {
    VolumeInterface {
        first: BoundaryRegion::whole(left, 0, true).unwrap(),
        second: BoundaryRegion::whole(right, right_normal, false).unwrap(),
        orientation,
    }
}

fn insert(parent: &NurbsVolume, axis: usize, n: i128, d: i128, multiplicity: usize) -> NurbsVolume {
    parent
        .insert_knot(axis, in_domain(domain(parent, axis), r(n, d)), multiplicity)
        .unwrap()
}

fn snapshot(parent: &NurbsVolume) -> String {
    let number = |n: i128| Json::Number(n.to_string());
    object([
        ("id", Json::String(parent.id.clone())),
        (
            "degrees",
            Json::Array(parent.degrees.map(|x| number(x as i128)).to_vec()),
        ),
        (
            "shape",
            Json::Array(parent.shape.map(|x| number(x as i128)).to_vec()),
        ),
        (
            "knots",
            Json::Array(
                parent
                    .knots
                    .iter()
                    .map(|axis| {
                        Json::Array(
                            axis.iter()
                                .map(|k| {
                                    Json::Array(vec![
                                        number(k.numerator()),
                                        number(k.denominator()),
                                    ])
                                })
                                .collect(),
                        )
                    })
                    .collect(),
            ),
        ),
        (
            "controls",
            Json::Array(
                parent
                    .controls
                    .iter()
                    .map(|h| Json::Array(h.map(|x| number(x.into())).to_vec()))
                    .collect(),
            ),
        ),
    ])
    .to_string()
}

#[test]
fn one_parent_receives_knots_and_neighbor_remains_byte_identical() {
    let left = parent("left", 0, IDENTITY, 0, [2, 2], 0);
    let right = parent("right", 0, IDENTITY, 1, [2, 2], 0);
    let before = snapshot(&right);
    let interface = face_pair(&left, &right, 0, IDENTITY);
    let refined = insert(&left, 1, 2, 5, 1);
    assert_eq!(refined.id, left.id);
    assert_ne!(refined.knots, left.knots);
    assert_eq!(refined.extract_bezier().unwrap().len(), 2);
    assert_eq!(right.extract_bezier().unwrap().len(), 1);
    let certificate = interface.compare(&refined, &right).unwrap();
    assert_eq!(certificate.compared_cells, 2);
    assert_eq!(snapshot(&right).as_bytes(), before.as_bytes());
    assert_eq!([refined.id.as_str(), right.id.as_str()], ["left", "right"]);
    assert!(certificate
        .method
        .contains("coefficient cross-product identities"));
}

#[test]
fn union_uses_numeric_rational_order_and_maximum_elevated_multiplicity() {
    let mut left = parent("a", 0, IDENTITY, 0, [2, 1], 0);
    let mut right = parent("b", 0, IDENTITY, 1, [2, 1], 0)
        .elevate_degree(1, 3)
        .unwrap();
    for (n, d, multiplicity) in [(1, 3, 1), (2, 3, 2)] {
        left = insert(&left, 1, n, d, multiplicity);
    }
    for (n, d, multiplicity) in [(1, 4, 1), (1, 3, 1), (1, 2, 2), (3, 4, 3)] {
        right = insert(&right, 1, n, d, multiplicity);
    }
    let proof = face_pair(&left, &right, 0, IDENTITY)
        .compare(&left, &right)
        .unwrap();
    assert_eq!(proof.comparison_degree, [3, 1]);
    assert_eq!(
        proof.common_knots[0]
            .iter()
            .map(|k| (k.parameter, k.multiplicity))
            .collect::<Vec<_>>(),
        vec![
            (r(0, 1), 4),
            (r(1, 4), 1),
            (r(1, 3), 2),
            (r(1, 2), 2),
            (r(2, 3), 3),
            (r(3, 4), 3),
            (r(1, 1), 4),
        ]
    );
    assert_eq!(proof.compared_cells, 6);
}

fn partial(interface: &mut VolumeInterface) {
    let fractions = [[r(1, 5), r(4, 5)], [r(1, 7), r(5, 7)]];
    for (canonical, fraction) in fractions.into_iter().enumerate() {
        let first = interface.first.domain[canonical];
        interface.first.domain[canonical] = fraction.map(|t| in_domain(first, t));
        let local = if interface.orientation.swap {
            1 - canonical
        } else {
            canonical
        };
        let flip = if canonical == 0 {
            interface.orientation.flip_first
        } else {
            interface.orientation.flip_second
        };
        let mapped = if flip {
            fraction.map(|t| r(t.denominator() - t.numerator(), t.denominator()))
        } else {
            fraction
        };
        let second = interface.second.domain[local];
        interface.second.domain[local] = if flip {
            [in_domain(second, mapped[1]), in_domain(second, mapped[0])]
        } else {
            mapped.map(|t| in_domain(second, t))
        };
    }
}

#[test]
fn all_swaps_and_reversals_compare_arbitrary_partial_subdomains() {
    let left = insert(&parent("a", 0, IDENTITY, 0, [2, 1], 3), 1, 1, 3, 1);
    for bits in 0..8 {
        let o = Orientation {
            swap: bits & 1 != 0,
            flip_first: bits & 2 != 0,
            flip_second: bits & 4 != 0,
        };
        let mut right = parent("b", 2, o, 1, [2, 1], 3);
        right = insert(&right, 0, 2, 5, 1);
        right = insert(&right, 1, 3, 5, 1);
        let mut interface = face_pair(&left, &right, 2, o);
        partial(&mut interface);
        let before = [snapshot(&left), snapshot(&right)];
        let proof = interface.compare(&left, &right).unwrap();
        assert!(proof.compared_cells > 1);
        assert_eq!([snapshot(&left), snapshot(&right)], before);
    }
}

fn affine_parent(id: &str, side: i64) -> NurbsVolume {
    let controls = (0..=1)
        .flat_map(|i| (0..=1).flat_map(move |j| (0..=1).map(move |k| [side + i, j, k, 1])))
        .collect();
    NurbsVolume {
        id: id.into(),
        degrees: [1; 3],
        shape: [2; 3],
        knots: std::array::from_fn(|_| vec![r(0, 1), r(0, 1), r(1, 1), r(1, 1)]),
        controls,
    }
}

#[test]
fn partial_parent_side_matches_a_complete_neighbor_and_ignores_the_other_half() {
    let mut left = insert(&affine_parent("larger", 0), 1, 1, 2, 1);
    // Only the unselected upper half becomes nonplanar. On the lower half,
    // the left trace is exactly (1,s,t), 0 <= s <= 1/2.
    for k in 0..2 {
        let index = (left.shape[1] + 2) * 2 + k;
        left.controls[index][0] += left.controls[index][3];
    }
    left = insert(&left, 1, 1, 3, 1);
    let mut right = affine_parent("smaller", 1);
    for h in &mut right.controls {
        *h = [2 * h[0], h[1], 2 * h[2], 2 * h[3]];
    }
    right = insert(&right, 1, 3, 5, 1);
    let mut interface = face_pair(&left, &right, 0, IDENTITY);
    interface.first.domain[0] = [r(0, 1), r(1, 2)];
    let untouched = snapshot(&right);
    let certificate = interface.compare(&left, &right).unwrap();
    assert_eq!(certificate.compared_cells, 3);
    assert_eq!(snapshot(&right), untouched);
    interface.first.domain[0] = [r(0, 1), r(1, 1)];
    assert!(matches!(
        interface.compare(&left, &right),
        Err(InterfaceError::TraceMismatch { .. })
    ));
}

#[test]
fn nonseparable_positive_polynomial_gauge_preserves_the_complete_trace() {
    let left = affine_parent("a", 0);
    let mut right = affine_parent("b", 1);
    right.degrees = [1, 2, 2];
    right.shape = [2, 3, 3];
    for axis in [1, 2] {
        right.knots[axis] = vec![r(0, 1); 3]
            .into_iter()
            .chain(vec![r(1, 1); 3])
            .collect();
    }
    // Independent closed-form Bernstein coefficients for (x,y,z,1)*(1+s+t).
    right.controls = (0..=1)
        .flat_map(|i| {
            (0..=2).flat_map(move |j| {
                (0..=2).map(move |k| {
                    let w = 4 + 2 * j + 2 * k;
                    [
                        (1 + i) * w,
                        2 * j + 4 * i64::from(j == 2) + j * k,
                        2 * k + 4 * i64::from(k == 2) + j * k,
                        w,
                    ]
                })
            })
        })
        .collect();
    let interface = face_pair(&left, &right, 0, IDENTITY);
    assert!(interface.compare(&left, &right).is_ok());
    // The corner values remain identical; a whole-polynomial check detects this.
    right.controls[4][1] += 1;
    assert!(matches!(
        interface.compare(&left, &right),
        Err(InterfaceError::TraceMismatch { .. })
    ));
}

#[test]
fn equal_locus_with_unproved_nonlinear_parameter_correspondence_is_refused() {
    let left = affine_parent("a", 0);
    let mut right = affine_parent("b", 1);
    for i in 0..2 {
        for j in 0..2 {
            for k in 0..2 {
                let index = (i * 2 + j) * 2 + k;
                if j == 1 {
                    right.controls[index] = right.controls[index].map(|x| x * 2);
                }
            }
        }
    }
    assert!(matches!(
        face_pair(&left, &right, 0, IDENTITY).compare(&left, &right),
        Err(InterfaceError::TraceMismatch { .. })
    ));
}

#[test]
fn malformed_regions_correspondences_and_budgets_are_typed_refusals() {
    let left = insert(&parent("a", 0, IDENTITY, 0, [2, 2], 1), 1, 1, 2, 1);
    let right = parent("b", 0, IDENTITY, 1, [2, 2], 1);
    let valid = face_pair(&left, &right, 0, IDENTITY);
    let before = [snapshot(&left), snapshot(&right)];
    let mut bad = valid.clone();
    bad.first.axis = 3;
    assert_eq!(bad.compare(&left, &right), Err(InterfaceError::InvalidAxis));
    bad = valid.clone();
    bad.second.parent_id = "unknown".into();
    assert_eq!(
        bad.compare(&left, &right),
        Err(InterfaceError::ParentIdentityMismatch)
    );
    bad = valid.clone();
    bad.second.domain[0].swap(0, 1);
    assert_eq!(
        bad.compare(&left, &right),
        Err(InterfaceError::EmptyOrReversedRegion)
    );
    bad = valid.clone();
    bad.second.domain[0][0] = r(-10, 1);
    assert_eq!(
        bad.compare(&left, &right),
        Err(InterfaceError::RegionOutsideParent)
    );
    bad = valid.clone();
    bad.orientation.flip_first = true;
    assert!(matches!(
        bad.compare(&left, &right),
        Err(InterfaceError::TraceMismatch { .. })
    ));
    assert_eq!(
        valid.compare_with_budget(&left, &right, 1),
        Err(InterfaceError::BudgetExceeded {
            required_cells: 2,
            budget: 1
        })
    );
    assert_eq!([snapshot(&left), snapshot(&right)], before);
}

fn pose(parent: &mut NurbsVolume, index: usize, translation: [i64; 3], n: i64, d: i64) {
    for h in &mut parent.controls {
        let [x, y, z, w] = *h;
        let point = match index % 6 {
            0 => [x, y, z],
            1 => [z, x, y],
            2 => [y, z, x],
            3 => [-y, x, z],
            4 => [x, -z, y],
            _ => [z, y, -x],
        };
        *h = [
            point[0] * n + translation[0] * d * w,
            point[1] * n + translation[1] * d * w,
            point[2] * n + translation[2] * d * w,
            d * w,
        ];
    }
}

#[test]
fn fifty_seeded_interfaces_preserve_parents_under_rigid_motion_and_scale() {
    let mut state = 0x6370_2461_13a9_b20d_u64;
    for case in 0..50 {
        let mut next = || {
            state = state.wrapping_mul(6364136223846793005).wrapping_add(1);
            state >> 32
        };
        let seed = next() as usize % 11;
        let normal = next() as usize % 3;
        let bits = case % 8;
        let orientation = Orientation {
            swap: bits & 1 != 0,
            flip_first: bits & 2 != 0,
            flip_second: bits & 4 != 0,
        };
        let degrees = [1 + case % 2, 1 + (case / 2) % 2];
        let mut left = parent("source", 0, IDENTITY, 0, degrees, seed);
        let mut right = parent("neighbor", normal, orientation, 1, degrees, seed);
        let translation = std::array::from_fn(|_| (next() % 17) as i64 - 8);
        let numerator = 1 + (next() % 3) as i64;
        let denominator = 1 + (next() % 2) as i64;
        pose(&mut left, case, translation, numerator, denominator);
        pose(&mut right, case, translation, numerator, denominator);
        let gauge = 1 + (next() % 5) as i64;
        for h in &mut right.controls {
            *h = h.map(|x| x * gauge);
        }
        left = left.elevate_degree(1, degrees[0] + 1).unwrap();
        left = insert(&left, 1, 1, 3, 1);
        left = insert(&left, 2, 3, 5, 1);
        if case % 3 == 0 {
            // Refinement normal to the interface adds volume spans but no
            // interface rectangle; only the outermost layer owns the side.
            left = insert(&left, 0, 1, 2, 1);
        }
        let axes = tangent_axes(normal);
        right = insert(&right, axes[0], 2, 5, 1);
        right = insert(&right, axes[1], 2, 3, 1);
        let mut interface = face_pair(&left, &right, normal, orientation);
        if case % 2 == 0 {
            partial(&mut interface);
        }
        let before = [snapshot(&left), snapshot(&right)];
        let proof = interface
            .compare(&left, &right)
            .unwrap_or_else(|e| panic!("case {case}: {e:?}"));
        assert!(proof.compared_cells >= 4);
        // Keep a large primitive scale on the stored lattice. Compare
        // physical coordinates exactly, including one-unit perturbations.
        use solidcraft_trivariate::nurbs_body::codec::{parent_json, parse_tensor_parent};
        let widen = |p| {
            let mut net = parse_tensor_parent::<i128>(&parent_json(p)).unwrap();
            for x in net.controls.iter_mut().flatten() {
                *x *= 1i128 << 70;
            }
            net
        };
        let (a, mut b) = (widen(&left), widen(&right));
        assert_eq!(interface.compare(&a, &b).unwrap(), proof);
        for h in &mut b.controls {
            h[0] += 1;
        }
        assert!(interface.compare(&a, &b).is_err());
        assert_eq!([snapshot(&left), snapshot(&right)], before, "case {case}");
    }
}
