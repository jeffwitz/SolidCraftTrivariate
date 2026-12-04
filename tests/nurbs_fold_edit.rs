use num_rational::BigRational as Q;
use num_traits::{One, ToPrimitive, Zero};
use solidcraft_trivariate::{
    constraint_system::Ratio,
    edge_ops::{EdgeOperation, RationalMeasure},
    embedded_edge_templates::prepare_collar,
    nurbs_fold_edit::{edit_canonical_fold, EditedFold, FoldEditError},
    nurbs_volume::{NurbsVolume, NurbsVolumeError},
    spatial_certificate::CertificateStatus,
};

fn q(n: i64, d: i64) -> Q {
    Q::new(n.into(), d.into())
}
fn ratio(n: i128, d: i128) -> Ratio {
    Ratio::new(n, d).unwrap()
}
fn multiplicity_signature(knots: &[Ratio]) -> Vec<usize> {
    let mut result = Vec::new();
    let mut previous = None;
    for knot in knots {
        if previous == Some(*knot) {
            *result.last_mut().unwrap() += 1;
        } else {
            result.push(1);
            previous = Some(*knot);
        }
    }
    result
}
fn measure(value: &Q) -> RationalMeasure {
    RationalMeasure {
        numerator: value.numer().to_i128().unwrap(),
        denominator: value.denom().to_i128().unwrap(),
    }
}
fn fillet(value: Q) -> EdgeOperation {
    EdgeOperation::Fillet {
        radius_mm: measure(&value),
    }
}
fn chamfer(a: Q, b: Q) -> EdgeOperation {
    EdgeOperation::Chamfer {
        setback_first_mm: measure(&a),
        setback_second_mm: measure(&b),
    }
}
fn flat(shape: [usize; 3], i: usize, j: usize, k: usize) -> usize {
    (i * shape[1] + j) * shape[2] + k
}

fn section_parent(inner: [[Q; 2]; 3], outer: [[Q; 2]; 3], height: Q, id: String) -> NurbsVolume {
    let shape = [3, 2, 3];
    let parent = NurbsVolume {
        id,
        degrees: [1, 1, 1],
        shape,
        knots: [
            vec![
                ratio(0, 1),
                ratio(0, 1),
                ratio(1, 1),
                ratio(2, 1),
                ratio(2, 1),
            ],
            vec![ratio(0, 1), ratio(0, 1), ratio(1, 1), ratio(1, 1)],
            vec![
                ratio(0, 1),
                ratio(0, 1),
                ratio(1, 3),
                ratio(1, 1),
                ratio(1, 1),
            ],
        ],
        controls: vec![[0, 0, 0, 1]; 18],
    };
    let levels = [Q::zero(), &height / q(4, 1), height];
    let mut net = Vec::new();
    for i in 0..3 {
        for j in 0..2 {
            for z in &levels {
                let p = if j == 0 { &inner[i] } else { &outer[i] };
                net.push([p[0].clone(), p[1].clone(), z.clone(), Q::one()]);
            }
        }
    }
    parent.replace_controls_exact(&net).unwrap()
}

fn generated(seed: usize) -> NurbsVolume {
    let x = q(8 + (seed % 5) as i64, 1);
    let y = q(9 + (seed % 7) as i64, 1);
    let a = q(2 + (seed % 3) as i64, 1);
    let b = q(2 + ((seed / 3) % 3) as i64, 1);
    let bend = if seed % 2 == 0 { Q::zero() } else { q(1, 3) };
    let inner = [
        [Q::zero(), b.clone()],
        [&a / q(2, 1) + &bend, &b / q(2, 1) + &bend],
        [a, Q::zero()],
    ];
    let outer = [[Q::zero(), y.clone()], [x.clone(), y], [x, Q::zero()]];
    let mut parent = section_parent(
        inner,
        outer,
        q(5 + (seed % 7) as i64, 1),
        format!("generated-fold-{seed}"),
    );
    // Generic exact angles, including nonorthogonal rational unit directions.
    let (cos, sin) = match seed % 4 {
        0 => (q(0, 1), q(1, 1)),
        1 => (q(3, 5), q(4, 5)),
        2 => (q(-3, 5), q(4, 5)),
        _ => (q(5, 13), q(12, 13)),
    };
    let controls = parent
        .controls
        .iter()
        .map(|h| {
            let p = h.map(|v| q(v, 1));
            [
                &p[0] + &cos * &p[1],
                &sin * &p[1],
                p[2].clone(),
                p[3].clone(),
            ]
        })
        .collect::<Vec<_>>();
    parent = parent.replace_controls_exact(&controls).unwrap();
    parent
}

fn transform(parent: &NurbsVolume, seed: usize) -> NurbsVolume {
    let scale = q(1 + (seed % 4) as i64, 1);
    let shift = [
        q(13 + seed as i64, 3),
        q(-7 - seed as i64, 5),
        q(11 + seed as i64, 2),
    ];
    let controls = parent
        .controls
        .iter()
        .map(|h| {
            let p = h.map(|v| q(v, 1));
            let rotated = [
                q(3, 5) * &p[0] - q(4, 5) * &p[1],
                q(4, 5) * &p[0] + q(3, 5) * &p[1],
                p[2].clone(),
            ];
            let axis = seed % 3;
            std::array::from_fn(|a| {
                if a == 3 {
                    p[3].clone()
                } else {
                    &scale * &rotated[(a + axis) % 3] + &shift[a] * &p[3]
                }
            })
        })
        .collect::<Vec<_>>();
    parent.replace_controls_exact(&controls).unwrap()
}

fn scaled_operation(operation: EdgeOperation, seed: usize) -> EdgeOperation {
    let factor = 1 + (seed % 4) as i128;
    let scale = |mut r: RationalMeasure| {
        r.numerator *= factor;
        r
    };
    match operation {
        EdgeOperation::Fillet { radius_mm } => EdgeOperation::Fillet {
            radius_mm: scale(radius_mm),
        },
        EdgeOperation::Chamfer {
            setback_first_mm,
            setback_second_mm,
        } => EdgeOperation::Chamfer {
            setback_first_mm: scale(setback_first_mm),
            setback_second_mm: scale(setback_second_mm),
        },
    }
}

fn assert_unchanged_interfaces(
    original: &NurbsVolume,
    edited: &NurbsVolume,
    contact_knots: [Ratio; 2],
) {
    let mut left = original.elevate_degree(0, 2).unwrap();
    let mut right = edited.clone();
    for knot in [contact_knots[0], ratio(1, 1), contact_knots[1]] {
        left = left.insert_knot(0, knot, 2).unwrap();
        right = right.insert_knot(0, knot, 2).unwrap();
    }
    assert_eq!(left.knots, right.knots);
    assert_eq!(left.shape, right.shape);
    let gauges = [q(left.controls[0][3], 1), q(right.controls[0][3], 1)];
    for i in 0..left.shape[0] {
        for j in 0..2 {
            for k in 0..left.shape[2] {
                if j == 0 || i == 0 || i == left.shape[0] - 1 {
                    let at = flat(left.shape, i, j, k);
                    assert_eq!(
                        left.controls[at].map(|v| q(v, 1) / &gauges[0]),
                        right.controls[at].map(|v| q(v, 1) / &gauges[1])
                    );
                }
            }
        }
    }
}

// Independent degree-four polynomial identity, not sampled circle fitting.
fn circle_identity(controls: &[[Q; 4]], center: &[Q; 3], radius: &Q) {
    let powers: [[Q; 3]; 4] = std::array::from_fn(|a| {
        [
            controls[0][a].clone(),
            q(2, 1) * (&controls[1][a] - &controls[0][a]),
            &controls[0][a] - q(2, 1) * &controls[1][a] + &controls[2][a],
        ]
    });
    let mut residual: [Q; 5] = std::array::from_fn(|_| Q::zero());
    for a in 0..3 {
        let p: [Q; 3] = std::array::from_fn(|k| &powers[a][k] - &center[a] * &powers[3][k]);
        for i in 0..3 {
            for j in 0..3 {
                residual[i + j] += &p[i] * &p[j];
            }
        }
    }
    for i in 0..3 {
        for j in 0..3 {
            residual[i + j] -= radius * radius * &powers[3][i] * &powers[3][j];
        }
    }
    assert!(residual.iter().all(Q::is_zero), "{residual:?}");
}

fn assert_profile(result: &EditedFold) {
    let start = result.parent.domain().unwrap()[2][0];
    for k in 0..2 {
        let value = result
            .parent
            .evaluate([result.contact_knots[k], Ratio::one(), start])
            .unwrap();
        assert_eq!(value.point, result.contacts[k]);
        if result.circle_center.is_some() {
            let tangent: [Q; 3] = std::array::from_fn(|a| {
                if k == 0 {
                    &result.corner[a] - &result.contacts[k][a]
                } else {
                    &result.contacts[k][a] - &result.corner[a]
                }
            });
            for a in 0..3 {
                let b = (a + 1) % 3;
                assert_eq!(
                    &value.derivatives[0][a] * &tangent[b],
                    &value.derivatives[0][b] * &tangent[a]
                );
            }
            let forward: Q = (0..3).map(|a| &value.derivatives[0][a] * &tangent[a]).sum();
            assert!(forward > Q::zero());
        }
    }
    let mut arcs = 0;
    for view in result.parent.extract_bezier().unwrap() {
        if view.domain[2][0] != ratio(0, 1)
            || view.domain[0][0]
                .cmp_value(&result.contact_knots[0])
                .is_lt()
            || view.domain[0][1]
                .cmp_value(&result.contact_knots[1])
                .is_gt()
        {
            continue;
        }
        let shape = view.block.degrees.map(|p| p + 1);
        let c = (0..3)
            .map(|i| view.block.controls[flat(shape, i, 1, 0)].map(|v| q(v, 1)))
            .collect::<Vec<_>>();
        if let Some(center) = &result.circle_center {
            circle_identity(&c, center, result.circle_radius.as_ref().unwrap());
        } else {
            let a = &result.contacts[0];
            let b = &result.contacts[1];
            for h in &c {
                let delta: [Q; 3] = std::array::from_fn(|i| &h[i] - &a[i] * &h[3]);
                let rail: [Q; 3] = std::array::from_fn(|i| &b[i] - &a[i]);
                for i in 0..3 {
                    let j = (i + 1) % 3;
                    assert_eq!(&delta[i] * &rail[j], &delta[j] * &rail[i]);
                }
            }
        }
        arcs += 1;
    }
    assert!(arcs > 0);
    assert!(result
        .certificate
        .spans
        .iter()
        .all(|(_, c)| c.status == CertificateStatus::Valid));
    if result.circle_center.is_some() {
        assert_contact_derivatives(result);
    }
}

fn assert_contact_derivatives(result: &EditedFold) {
    let views = result.parent.extract_bezier().unwrap();
    for knot in result.contact_knots {
        assert_eq!(
            result.parent.knots[0]
                .iter()
                .filter(|v| **v == knot)
                .count(),
            2
        );
        for left in views.iter().filter(|v| v.domain[0][1] == knot) {
            let right = views
                .iter()
                .find(|v| {
                    v.domain[0][0] == knot
                        && v.domain[1] == left.domain[1]
                        && v.domain[2] == left.domain[2]
                })
                .unwrap();
            let width = |v: &solidcraft_trivariate::nurbs_volume::BezierCellView| {
                let [a, b] =
                    v.domain[0].map(|r| Q::new(r.numerator().into(), r.denominator().into()));
                b - a
            };
            let stride = (left.block.degrees[1] + 1) * (left.block.degrees[2] + 1);
            let lg = q(left.block.controls[2 * stride][3], 1);
            let rg = q(right.block.controls[0][3], 1);
            for row in 0..stride {
                for axis in 0..4 {
                    let l = |i: usize| q(left.block.controls[i * stride + row][axis], 1) / &lg;
                    let r = |i: usize| q(right.block.controls[i * stride + row][axis], 1) / &rg;
                    assert_eq!(l(2), r(0));
                    assert_eq!((l(2) - l(1)) / width(left), (r(1) - r(0)) / width(right));
                }
            }
        }
    }
}

#[test]
fn fifty_folded_parents_keep_exact_interfaces_and_profile_under_rigid_poses() {
    for seed in 0..50 {
        let source = generated(seed);
        let original = source.clone();
        let operations = [
            fillet(q(2 + (seed % 4) as i64, 16)),
            chamfer(q(5 + (seed % 5) as i64, 20), q(2 + (seed % 3) as i64, 10)),
        ];
        let mut layouts = Vec::new();
        for operation in operations {
            let result = edit_canonical_fold(&source, operation)
                .unwrap_or_else(|e| panic!("seed {seed}: {e:?}"));
            assert_eq!(result.parent.id, source.id);
            assert!(!result.material_added);
            assert_eq!(
                result.variant_a,
                seed % 2 == 0,
                "seed {seed}, operation {operation:?}"
            );
            assert_eq!(result.right_angle, seed % 4 == 0);
            assert_unchanged_interfaces(&source, &result.parent, result.contact_knots);
            assert_profile(&result);
            layouts.push((
                result.parent.degrees,
                result.parent.knots.clone(),
                result.parent.shape,
                result.contact_knots,
            ));
            let posed = transform(&source, seed);
            let posed_result = edit_canonical_fold(&posed, scaled_operation(operation, seed))
                .unwrap_or_else(|e| panic!("pose seed {seed}: {e:?}"));
            assert_eq!(posed_result.parent, transform(&result.parent, seed));
            assert_unchanged_interfaces(&posed, &posed_result.parent, posed_result.contact_knots);
            assert_profile(&posed_result);
        }
        assert_eq!(layouts[0].0, layouts[1].0);
        assert_eq!(layouts[0].2, layouts[1].2);
        assert_eq!(layouts[0].1[1..], layouts[1].1[1..]);
        assert_eq!(
            multiplicity_signature(&layouts[0].1[0]),
            multiplicity_signature(&layouts[1].1[0]),
            "replacement retains the same degree-two knot multiplicity structure"
        );
        for layout in &layouts {
            for contact in layout.3 {
                assert_eq!(
                    layout.1[0].iter().filter(|knot| **knot == contact).count(),
                    2
                );
            }
        }
        assert_eq!(source, original);
    }
}

#[test]
fn nonaffine_parameter_speed_on_a_straight_inner_rail_keeps_variant_b() {
    let mut source = generated(0);
    let mut controls = source
        .controls
        .iter()
        .map(|h| h.map(|n| q(n, 1)))
        .collect::<Vec<_>>();
    for k in 0..source.shape[2] {
        for a in 0..3 {
            controls[flat(source.shape, 1, 0, k)][a] = (&controls[flat(source.shape, 0, 0, k)][a]
                * q(2, 1)
                + &controls[flat(source.shape, 2, 0, k)][a])
                / q(3, 1);
        }
    }
    source = source.replace_controls_exact(&controls).unwrap();
    let result = edit_canonical_fold(&source, fillet(q(1, 4))).unwrap();
    assert!(!result.variant_a);
    assert_eq!(
        result.parent.knots[0]
            .iter()
            .filter(|&&k| k == ratio(1, 1))
            .count(),
        2
    );
    assert_unchanged_interfaces(&source, &result.parent, result.contact_knots);
}

#[test]
fn concave_fold_reports_added_material_and_an_explicit_clearance_triangle() {
    let p = |x, y| [q(x, 1), q(y, 1)];
    let fan = [
        [p(0, 0), p(4, 0), p(0, 4), p(-4, 4)],
        [p(0, 0), p(-4, 4), p(-4, 0), p(0, -4)],
    ];
    let prepared = prepare_collar(&fan, &q(1, 2), &[]).unwrap();
    let fold = &prepared.folds[0];
    let source = section_parent(
        fold.inner.clone(),
        fold.outer.clone(),
        q(3, 1),
        "concave-fold".into(),
    );
    for op in [fillet(q(1, 100)), chamfer(q(1, 100), q(1, 80))] {
        let result = edit_canonical_fold(&source, op).unwrap();
        assert!(result.material_added);
        assert!(result.right_angle);
        assert_eq!(
            result.contact_triangle,
            [
                result.contacts[0].clone(),
                result.corner.clone(),
                result.contacts[1].clone()
            ]
        );
        assert_unchanged_interfaces(&source, &result.parent, result.contact_knots);
        assert_profile(&result);
    }
}

fn assert_refusal(parent: &NurbsVolume, operation: EdgeOperation) -> FoldEditError {
    let snapshot = parent.clone();
    let error = edit_canonical_fold(parent, operation).unwrap_err();
    assert_eq!(parent, &snapshot);
    error
}

#[test]
fn malformed_metric_and_exhausted_edits_refuse_atomically() {
    let source = generated(0);
    let good = fillet(q(1, 4));
    assert!(matches!(
        assert_refusal(&source, fillet(q(0, 1))),
        FoldEditError::Profile(_)
    ));
    assert!(matches!(
        assert_refusal(&source, fillet(q(30, 1))),
        FoldEditError::Profile(_)
    ));
    let tiny = EdgeOperation::Fillet {
        radius_mm: RationalMeasure {
            numerator: 1,
            denominator: 1_i128 << 120,
        },
    };
    assert_eq!(
        assert_refusal(&source, tiny),
        FoldEditError::Parent(NurbsVolumeError::CoefficientOverflow)
    );
    let mut flat_source = source.clone();
    for h in &mut flat_source.controls {
        h[2] = 0;
    }
    assert_eq!(
        assert_refusal(&flat_source, good),
        FoldEditError::IrrationalMetricFrame
    );
    let mut zero_extent = source.clone();
    for k in 0..zero_extent.shape[2] {
        zero_extent.controls[flat(zero_extent.shape, 0, 1, k)] =
            zero_extent.controls[flat(zero_extent.shape, 1, 1, k)];
    }
    assert_eq!(
        assert_refusal(&zero_extent, good),
        FoldEditError::IrrationalMetricFrame
    );
    let mut nonprismatic = source.clone();
    nonprismatic.controls[0][2] += 1;
    assert_eq!(
        assert_refusal(&nonprismatic, good),
        FoldEditError::UnsupportedParent
    );
    let mut unequal = source.clone();
    unequal.controls[0][3] += 1;
    assert_eq!(
        assert_refusal(&unequal, good),
        FoldEditError::UnsupportedParent
    );
    let mut irrational = source.clone();
    for h in &mut irrational.controls {
        h[1] += h[0];
    }
    assert_eq!(
        assert_refusal(&irrational, good),
        FoldEditError::IrrationalMetricFrame
    );
    let mut malformed = source.clone();
    malformed.controls.pop();
    assert!(matches!(
        assert_refusal(&malformed, good),
        FoldEditError::Parent(_)
    ));
}

#[test]
fn contact_triangle_and_tail_guards_detect_geometric_near_misses() {
    let p = |x, y| [q(x, 1), q(y, 1)];
    let close = section_parent(
        [p(0, 4), p(9, 9), p(4, 0)],
        [p(0, 10), p(10, 10), p(10, 0)],
        q(5, 1),
        "close-inner".into(),
    );
    assert_eq!(
        assert_refusal(&close, fillet(q(2, 1))),
        FoldEditError::TreatmentTouchesUnchangedBoundary
    );
    let regular = section_parent(
        [p(0, 4), p(2, 2), p(4, 0)],
        [p(0, 10), p(10, 10), p(10, 0)],
        q(5, 1),
        "rail-bound".into(),
    );
    assert_eq!(
        assert_refusal(&regular, fillet(q(7, 1))),
        FoldEditError::TailNotMonotone
    );
}

/// Regression (generality sweep, corpus case gen06): an unbalanced concave
/// fold from the ray-based collar, outer rails of lengths 5/4 and 5/32 and a
/// far inner point. Derivative-placed fillet contact knots put the inner
/// point of the short-side contact half-way along the long inner rail and
/// the span next to the crease had a negative Jacobian
/// (`CertificateNegative`) at a radius of 1/32, while a radius of 1/8 was
/// accepted. The fillet must be accepted, keep exact C1 contact derivatives
/// and be invariant under the rigid poses of this file.
#[test]
fn unbalanced_concave_fold_accepts_small_fillets() {
    let p = |x: Q, y: Q| [x, y];
    let inner = [
        p(q(-11, 2), q(-25, 6)),
        p(q(11, 8), q(1, 8)),
        p(q(41, 24), q(1, 3)),
    ];
    let outer = [
        p(q(-1, 1), q(-3, 4)),
        p(q(0, 1), q(0, 1)),
        p(q(-3, 32), q(1, 8)),
    ];
    let source = section_parent(inner, outer, q(12, 1), "unbalanced-concave-fold".into());
    for radius in [q(1, 32), q(1, 64), q(1, 8)] {
        let result = edit_canonical_fold(&source, fillet(radius.clone()))
            .unwrap_or_else(|e| panic!("fillet {radius}: {e:?}"));
        assert!(result.material_added);
        assert_unchanged_interfaces(&source, &result.parent, result.contact_knots);
        assert_profile(&result);
        for seed in 0..6 {
            let posed = transform(&source, seed);
            let operation = scaled_operation(fillet(radius.clone()), seed);
            let posed_result = edit_canonical_fold(&posed, operation)
                .unwrap_or_else(|e| panic!("pose {seed}, fillet {radius}: {e:?}"));
            assert_eq!(posed_result.parent, transform(&result.parent, seed));
        }
    }
}

/// Regression (generality sweep, corpus case gen19): the natural chamfer
/// partition of this concave fold gave a contact knot with 34-bit numerator
/// and denominator (15161506067/15272357046); inserting it produced 70-bit
/// controls and the edit refused with `Parent(CoefficientOverflow)` at
/// setbacks of 1/64 mm. The knots are only constrained by inequalities;
/// the simplest admissible rationals keep the stored controls small. The
/// chamfer must be accepted with its exact profile, in both orientations and
/// under the rigid poses of this file (setbacks below the short rail, 19/256).
#[test]
fn chamfer_knots_with_overflowing_denominators_use_simplest_rationals() {
    let p = |x: Q, y: Q| [x, y];
    let inner = [
        p(q(11, 2), q(151, 128)),
        p(q(-22259127, 1537497088), q(16142115, 192187136)),
        p(q(-665, 768), q(-19, 96)),
    ];
    let outer = [
        p(q(3, 4), q(0, 1)),
        p(q(0, 1), q(0, 1)),
        p(q(0, 1), q(-19, 256)),
    ];
    let source = section_parent(inner, outer, q(10, 1), "overflowing-chamfer-fold".into());
    for (a, b) in [
        (q(1, 64), q(1, 32)),
        (q(1, 32), q(1, 64)),
        (q(1, 16), q(1, 16)),
    ] {
        let result = edit_canonical_fold(&source, chamfer(a.clone(), b.clone()))
            .unwrap_or_else(|e| panic!("chamfer ({a}, {b}): {e:?}"));
        assert!(result.material_added);
        assert_unchanged_interfaces(&source, &result.parent, result.contact_knots);
        assert_profile(&result);
        for seed in 0..6 {
            let posed = transform(&source, seed);
            let posed_result = edit_canonical_fold(
                &posed,
                scaled_operation(chamfer(a.clone(), b.clone()), seed),
            )
            .unwrap_or_else(|e| panic!("pose {seed}, chamfer ({a}, {b}): {e:?}"));
            assert_eq!(posed_result.parent, transform(&result.parent, seed));
        }
    }
}
