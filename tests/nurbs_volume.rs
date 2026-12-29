use num_rational::BigRational as Q;
use num_traits::{One, ToPrimitive, Zero};
use solidcraft_trivariate::{
    bracket::BracketBlock,
    constraint_system::Ratio,
    exact::bezier,
    nurbs_volume::{ExactVolumeEvaluation, NurbsVolume, NurbsVolumeError as E},
};

fn r(n: i128, d: i128) -> Ratio {
    Ratio::new(n, d).unwrap()
}
fn q(r: Ratio) -> Q {
    Q::new(r.numerator().into(), r.denominator().into())
}
fn ratio(q: Q) -> Ratio {
    r(q.numer().to_i128().unwrap(), q.denom().to_i128().unwrap())
}
fn idx(shape: [usize; 3], at: [usize; 3]) -> usize {
    (at[0] * shape[1] + at[1]) * shape[2] + at[2]
}
fn coords(shape: [usize; 3]) -> impl Iterator<Item = [usize; 3]> {
    (0..shape[0])
        .flat_map(move |i| (0..shape[1]).flat_map(move |j| (0..shape[2]).map(move |k| [i, j, k])))
}

/// A separate de Boor evaluator, independent of production's Cox basis sums.
fn de_boor(p: usize, knots: &[Q], points: &[[Q; 4]], u: &Q) -> [Q; 4] {
    let k = if *u == knots[points.len()] {
        points.len() - 1
    } else {
        (p..points.len())
            .find(|&i| knots[i] <= *u && *u < knots[i + 1])
            .unwrap()
    };
    let mut work = points[k - p..=k].to_vec();
    for level in 1..=p {
        for j in (level..=p).rev() {
            let i = k - p + j;
            let alpha = (u - &knots[i]) / (&knots[i + p - level + 1] - &knots[i]);
            work[j] = std::array::from_fn(|c| {
                (Q::one() - &alpha) * &work[j - 1][c] + &alpha * &work[j][c]
            });
        }
    }
    work[p].clone()
}

fn map_axis(
    shape: [usize; 3],
    points: &[[Q; 4]],
    axis: usize,
    f: impl Fn(&[[Q; 4]]) -> Vec<[Q; 4]>,
) -> ([usize; 3], Vec<[Q; 4]>) {
    let mut lines = shape;
    lines[axis] = 1;
    let mut next_shape = shape;
    let mut next = Vec::new();
    for mut at in coords(lines) {
        let line: Vec<_> = (0..shape[axis])
            .map(|i| {
                at[axis] = i;
                points[idx(shape, at)].clone()
            })
            .collect();
        let result = f(&line);
        if next.is_empty() {
            next_shape[axis] = result.len();
            next = vec![std::array::from_fn(|_| Q::zero()); next_shape.iter().product()];
        }
        for (i, p) in result.into_iter().enumerate() {
            at[axis] = i;
            next[idx(next_shape, at)] = p;
        }
    }
    (next_shape, next)
}

fn reference_homogeneous(
    degrees: [usize; 3],
    knots: &[Vec<Q>; 3],
    mut shape: [usize; 3],
    mut net: Vec<[Q; 4]>,
    at: &[Q; 3],
) -> [Q; 4] {
    for axis in 0..3 {
        (shape, net) = map_axis(shape, &net, axis, |line| {
            vec![de_boor(degrees[axis], &knots[axis], line, &at[axis])]
        });
    }
    net[0].clone()
}

fn reference(parent: &NurbsVolume, at: [Ratio; 3]) -> ExactVolumeEvaluation {
    let knots = parent
        .knots
        .clone()
        .map(|k| k.into_iter().map(q).collect::<Vec<_>>());
    let net: Vec<_> = parent
        .controls
        .iter()
        .map(|h| h.map(|x| Q::from_integer(x.into())))
        .collect();
    let at = at.map(q);
    let h = reference_homogeneous(parent.degrees, &knots, parent.shape, net.clone(), &at);
    let derivatives = std::array::from_fn(|axis| {
        let mut d = parent.degrees;
        let mut k = knots.clone();
        let (shape, dn) = map_axis(parent.shape, &net, axis, |line| {
            (0..line.len() - 1)
                .map(|i| {
                    std::array::from_fn(|c| {
                        Q::from_integer(d[axis].into()) * (&line[i + 1][c] - &line[i][c])
                            / (&k[axis][i + d[axis] + 1] - &k[axis][i + 1])
                    })
                })
                .collect()
        });
        d[axis] -= 1;
        k[axis] = k[axis][1..k[axis].len() - 1].to_vec();
        let dh = reference_homogeneous(d, &k, shape, dn, &at);
        std::array::from_fn(|c| (&dh[c] * &h[3] - &h[c] * &dh[3]) / (&h[3] * &h[3]))
    });
    ExactVolumeEvaluation {
        point: std::array::from_fn(|c| &h[c] / &h[3]),
        derivatives,
    }
}

fn generated(seed: u64) -> NurbsVolume {
    let degrees = std::array::from_fn(|a| 1 + ((seed / (3_u64.pow(a as u32))) % 3) as usize);
    let knots = std::array::from_fn(|axis| {
        let a = axis as i128;
        // Rational nonuniform knots on an affine image of [0,1/4,3/4,1].
        // Keep this positive corpus inside the existing i64 extraction budget.
        let mut k = vec![r(-a, 2); degrees[axis] + 1];
        k.extend(vec![
            r(1 - a, 4);
            if (seed + axis as u64) % 4 == 0 {
                degrees[axis]
            } else {
                1
            }
        ]);
        k.push(r(3 + a, 4));
        k.extend(vec![r(2 + a, 2); degrees[axis] + 1]);
        k
    });
    let shape = std::array::from_fn(|a| knots[a].len() - degrees[a] - 1);
    let mut state = seed.wrapping_add(1);
    let weights: [Vec<i64>; 3] = std::array::from_fn(|a| {
        (0..shape[a])
            .map(|_| {
                state = state
                    .wrapping_mul(6364136223846793005)
                    .wrapping_add(1442695040888963407);
                1 + ((state >> 32) % 3) as i64
            })
            .collect()
    });
    let scale = 1 + (seed % 3) as i64;
    let shift = [seed as i64 - 31, 17 - seed as i64, seed as i64 / 2 - 9];
    let controls = coords(shape)
        .map(|at| {
            let w = (0..3).map(|a| weights[a][at[a]]).product::<i64>();
            let mut x = at.map(|i| i as i64 * scale);
            x.rotate_left(seed as usize % 3);
            if seed % 2 != 0 {
                x[0] = -x[0];
                x[1] = -x[1];
            }
            [
                (x[0] + shift[0]) * w,
                (x[1] + shift[1]) * w,
                (x[2] + shift[2]) * w,
                w,
            ]
        })
        .collect();
    NurbsVolume {
        id: format!("generated-parent-{seed}"),
        degrees,
        knots,
        shape,
        controls,
    }
}

/// Complete homogeneous coefficient identity on every common span. This is
/// stronger than sampling and includes all derivatives with domain scaling.
fn assert_same_map(original: &NurbsVolume, edited: &NurbsVolume) {
    let source = original
        .extract_bezier()
        .unwrap_or_else(|e| panic!("source {} extraction: {e:?}", original.id));
    for child in edited
        .extract_bezier()
        .unwrap_or_else(|e| panic!("edited {} extraction: {e:?}", edited.id))
    {
        let old = source
            .iter()
            .find(|old| {
                (0..3).all(|a| {
                    q(old.domain[a][0]) <= q(child.domain[a][0])
                        && q(child.domain[a][1]) <= q(old.domain[a][1])
                })
            })
            .unwrap();
        let mut left: Vec<_> = old
            .block
            .controls
            .iter()
            .map(|h| h.map(|x| Q::from_integer(x.into())))
            .collect();
        let mut right: Vec<_> = child
            .block
            .controls
            .iter()
            .map(|h| h.map(|x| Q::from_integer(x.into())))
            .collect();
        let mut ls = old.block.degrees.map(|p| p + 1);
        let mut rs = child.block.degrees.map(|p| p + 1);
        for a in 0..3 {
            let width = q(old.domain[a][1]) - q(old.domain[a][0]);
            let interval = child.domain[a].map(|u| (q(u) - q(old.domain[a][0])) / &width);
            (ls, left) = map_axis(ls, &left, a, |line| {
                bezier::restrict(line, &interval[0], &interval[1]).unwrap()
            });
            let degree = old.block.degrees[a].max(child.block.degrees[a]);
            (ls, left) = map_axis(ls, &left, a, |line| bezier::elevate(line, degree).unwrap());
            (rs, right) = map_axis(rs, &right, a, |line| bezier::elevate(line, degree).unwrap());
        }
        assert_eq!(ls, rs);
        let gauge = &right[0][3] / &left[0][3];
        for (a, b) in left.iter().zip(&right) {
            for c in 0..4 {
                assert_eq!(&a[c] * &gauge, b[c], "{} {:?}", edited.id, child.domain);
            }
        }
    }
}

#[test]
fn sixty_seeded_parents_preserve_complete_maps_and_derivatives() {
    for seed in 0..60 {
        let original = generated(seed);
        original.validate().unwrap();
        let axis = (seed as usize * 5 + seed as usize / 3) % 3;
        let a = axis as i128;
        let new_knot = ratio(
            (q(r(1 - a, 4)) * Q::from_integer(2.into()) + q(r(3 + a, 4)))
                / Q::from_integer(3.into()),
        );
        let inserted = original
            .insert_knot(axis, new_knot, original.degrees[axis])
            .unwrap();
        assert_eq!(original.id, inserted.id);
        assert_same_map(&original, &inserted);
        let elevated = inserted
            .elevate_degree(axis, inserted.degrees[axis] + 1)
            .unwrap();
        assert_eq!(original.id, elevated.id);
        assert_same_map(&original, &elevated);
        let removed = inserted.remove_knot(axis, new_knot, 0).unwrap();
        assert_same_map(&original, &removed);
        let domain = original.domain().unwrap();
        for fraction in [r(1, 7), r(4, 5)] {
            let at = domain.map(|ab| ratio(q(ab[0]) + (q(ab[1]) - q(ab[0])) * q(fraction)));
            let expected = reference(&original, at);
            assert_eq!(
                original.evaluate(at).unwrap(),
                expected,
                "source seed {seed}"
            );
            assert_eq!(
                inserted.evaluate(at).unwrap(),
                expected,
                "inserted seed {seed}"
            );
            assert_eq!(
                elevated.evaluate(at).unwrap(),
                expected,
                "elevated seed {seed}"
            );
        }
        assert_eq!(original, generated(seed), "source mutated");
    }
}

#[test]
fn elevation_preserves_continuity_instead_of_storing_c0_cells() {
    let p = generated(13); // quadratic in every direction
    let out = p.elevate_degree(0, 4).unwrap();
    assert_eq!(out.degrees[0], 4);
    for u in [r(1, 4), r(3, 4)] {
        let before = p.knots[0].iter().filter(|&&k| k == u).count();
        let after = out.knots[0].iter().filter(|&&k| k == u).count();
        assert_eq!(after, before + 2);
        assert_eq!(p.degrees[0] - before, out.degrees[0] - after);
    }
    assert_same_map(&p, &out);
}

fn unit_box() -> BracketBlock {
    BracketBlock {
        id: "stable-parent".into(),
        degrees: [1; 3],
        controls: coords([2; 3])
            .map(|at| [at[0] as i64, at[1] as i64, at[2] as i64, 1])
            .collect(),
    }
}

#[test]
fn bezier_adapter_and_parent_derivatives_retain_parameter_domains() {
    let block = unit_box();
    let p = NurbsVolume::from_bezier(&block).unwrap();
    assert_eq!(p.id, block.id);
    assert_eq!(p.controls, block.controls);
    let mut stretched = p.clone();
    stretched.knots = [
        vec![r(-1, 1), r(-1, 1), r(2, 1), r(2, 1)],
        vec![r(0, 1), r(0, 1), r(5, 2), r(5, 2)],
        vec![r(1, 3), r(1, 3), r(2, 3), r(2, 3)],
    ];
    let ev = stretched.evaluate([r(0, 1), r(1, 1), r(1, 2)]).unwrap();
    assert_eq!(ev.point, [q(r(1, 3)), q(r(2, 5)), q(r(1, 2))]);
    assert_eq!(
        ev.derivatives,
        [
            [q(r(1, 3)), Q::zero(), Q::zero()],
            [Q::zero(), q(r(2, 5)), Q::zero()],
            [Q::zero(), Q::zero(), q(r(3, 1))]
        ]
    );
    let views = stretched
        .insert_knot(0, r(1, 5), 1)
        .unwrap()
        .extract_bezier()
        .unwrap();
    assert_eq!(views.len(), 2);
    assert_eq!(views[0].domain[0], [r(-1, 1), r(1, 5)]);
    assert_eq!(views[1].domain[0], [r(1, 5), r(2, 1)]);
    assert_eq!(views[0].parent_id, block.id);
}

#[test]
fn nonremovable_knots_and_real_storage_overflow_are_atomic_refusals() {
    let p = NurbsVolume::from_bezier(&unit_box()).unwrap();
    let mut kink = p.insert_knot(0, r(1, 2), 1).unwrap();
    for point in kink.controls.iter_mut().skip(8) {
        point[0] += point[3];
    }
    let unchanged = kink.clone();
    assert_eq!(kink.remove_knot(0, r(1, 2), 0), Err(E::KnotRemovalFailed));
    assert_eq!(kink, unchanged);
    let mut wide = p.clone();
    for h in &mut wide.controls {
        h[0] *= i64::MAX;
    }
    let unchanged = wide.clone();
    assert_eq!(wide.insert_knot(0, r(1, 3), 1), Err(E::CoefficientOverflow));
    assert_eq!(wide, unchanged);
    let mut invalid = unit_box();
    invalid.degrees[0] = usize::MAX;
    assert_eq!(NurbsVolume::from_bezier(&invalid), Err(E::InvalidDegree));
}

#[test]
fn malformed_inputs_and_explicit_budgets_are_refused() {
    let original = NurbsVolume::from_bezier(&unit_box()).unwrap();
    let mut bad = original.clone();
    bad.controls[0][3] = 0;
    assert_eq!(bad.validate(), Err(E::NonPositiveWeight));
    bad = original.clone();
    bad.knots[0][1] = r(1, 2);
    assert_eq!(bad.validate(), Err(E::NotClamped));
    bad = original.clone();
    bad.knots[1].swap(1, 2);
    assert_eq!(bad.validate(), Err(E::InvalidKnots));
    bad = original.clone();
    bad.controls.pop();
    assert_eq!(bad.validate(), Err(E::InvalidShape));
    bad = original.clone();
    bad.shape = [usize::MAX, 2, 2];
    assert_eq!(bad.validate(), Err(E::BudgetExceeded));
    assert_eq!(
        original.insert_knot(0, r(1, 2), 2),
        Err(E::InvalidTargetMultiplicity)
    );
    assert_eq!(original.insert_knot(0, r(1, 1), 1), Err(E::OutsideDomain));
    assert_eq!(
        original.evaluate([r(-1, 1), r(1, 2), r(1, 2)]),
        Err(E::OutsideDomain)
    );
    let shape = [128, 128, 4];
    let mut large = original.clone();
    large.shape = shape;
    large.knots = shape.map(|n| {
        [
            vec![r(0, 1)],
            (0..n).map(|i| r(i as i128, 1)).collect(),
            vec![r(n as i128 - 1, 1)],
        ]
        .concat()
    });
    large.controls = coords(shape)
        .map(|at| [at[0] as i64, at[1] as i64, at[2] as i64, 1])
        .collect();
    large.validate().unwrap();
    let unchanged = large.clone();
    assert_eq!(large.insert_knot(2, r(1, 2), 1), Err(E::BudgetExceeded));
    assert_eq!(large.extract_bezier(), Err(E::BudgetExceeded));
    assert_eq!(large, unchanged);
    assert_eq!(original, NurbsVolume::from_bezier(&unit_box()).unwrap());
}

#[test]
fn endpoint_and_knot_derivatives_follow_the_documented_one_sided_convention() {
    let parent = NurbsVolume::from_bezier(&unit_box()).unwrap();
    let mut kink = parent.insert_knot(0, r(1, 2), 1).unwrap();
    for point in kink.controls.iter_mut().skip(8) {
        point[0] += point[3];
    }
    for (u, position, derivative) in [
        (r(0, 1), r(0, 1), r(1, 1)),
        (r(1, 4), r(1, 4), r(1, 1)),
        (r(1, 2), r(1, 2), r(3, 1)),
        (r(3, 4), r(5, 4), r(3, 1)),
        (r(1, 1), r(2, 1), r(3, 1)),
    ] {
        let at = [u, r(0, 1), r(1, 1)];
        let value = kink.evaluate(at).unwrap();
        assert_eq!(value, reference(&kink, at));
        assert_eq!(value.point, [q(position), Q::zero(), Q::one()]);
        assert_eq!(value.derivatives[0], [q(derivative), Q::zero(), Q::zero()]);
    }
    let raised = kink.elevate_degree(0, 3).unwrap();
    assert_eq!(
        raised.evaluate([r(1, 2), r(0, 1), r(1, 1)]),
        kink.evaluate([r(1, 2), r(0, 1), r(1, 1)])
    );
}

#[test]
fn curve_adapter_preserves_preexisting_discontinuities_when_refining_elsewhere() {
    let spans = solidcraft_trivariate::exact::nurbs::extract_clamped_bezier(
        2,
        &[0, 0, 0, 1, 1, 1, 2, 3, 3, 3],
        &[
            [0, 0, 1],
            [1, 0, 1],
            [2, 0, 1],
            [4, 0, 1],
            [5, 1, 1],
            [6, 0, 1],
            [7, 0, 1],
        ],
    )
    .unwrap();
    assert_eq!(spans.len(), 3);
    assert_eq!(spans[0].controls, [[0, 0, 2], [2, 0, 2], [4, 0, 2]]);
    assert_eq!(spans[1].controls, [[8, 0, 2], [10, 2, 2], [11, 1, 2]]);
    assert_eq!(spans[2].controls, [[11, 1, 2], [12, 0, 2], [14, 0, 2]]);
    assert_eq!(spans[0].interval, [0, 1]);
    assert_eq!(spans[1].interval, [1, 2]);
    assert_eq!(spans[2].interval, [2, 3]);
}

#[test]
fn retained_rational_knot_storage_counterexample_is_an_atomic_refusal() {
    use solidcraft_trivariate::json::parse;
    let data = parse(include_str!("counterexamples/nurbs_extraction_i64.json")).unwrap();
    let p = data.field("parent").unwrap();
    let array = |key| p.field(key).unwrap().items().unwrap();
    let original = NurbsVolume {
        id: p.field("id").unwrap().text().unwrap().into(),
        degrees: std::array::from_fn(|a| array("degrees")[a].number().unwrap()),
        knots: std::array::from_fn(|a| {
            array("knots")[a]
                .items()
                .unwrap()
                .iter()
                .map(|u| {
                    let pair = u.items().unwrap();
                    r(pair[0].number().unwrap(), pair[1].number().unwrap())
                })
                .collect()
        }),
        shape: std::array::from_fn(|a| array("shape")[a].number().unwrap()),
        controls: array("controls")
            .iter()
            .map(|p| {
                let h = p.items().unwrap();
                std::array::from_fn(|c| h[c].number().unwrap())
            })
            .collect(),
    };
    original.validate().unwrap();
    let unchanged = original.clone();
    let inserted = original.insert_knot(0, r(43, 60), 3).unwrap();
    let elevated = inserted.elevate_degree(0, 4).unwrap();
    assert_eq!(inserted.extract_bezier().unwrap().len(), 36);
    let unchanged_elevated = elevated.clone();
    assert_eq!(elevated.extract_bezier(), Err(E::CoefficientOverflow));
    assert_eq!(elevated, unchanged_elevated);
    assert_eq!(original, unchanged);
}

#[test]
fn fully_partitioned_lattices_keep_primitive_cell_gauges_and_knots() {
    use num_integer::Integer;
    use solidcraft_trivariate::nurbs_volume::WideNurbsVolume;
    let mut random = 0xbd62a7e5_u64;
    let mut next = || {
        random = random.wrapping_mul(6364136223846793005).wrapping_add(1);
        (random >> 32) as usize
    };
    for trial in 0..50usize {
        let mut degree = [1 + next() % 8, 1 + next() % 3, 1 + next() % 3];
        degree.rotate_left(trial % 3);
        let counts = [2 + next() % 4, 1 + next() % 2, 1 + next() % 2];
        let shape = std::array::from_fn(|k| counts[k] * degree[k] + 1);
        let parameter =
            |a: usize, i: usize| r((i * i) as i128 - (trial + 1) as i128, counts[a] as i128);
        let knots = std::array::from_fn(|k| {
            (0..=counts[k])
                .flat_map(|i| {
                    std::iter::repeat_n(
                        parameter(k, i),
                        degree[k] + usize::from(i == 0 || i == counts[k]),
                    )
                })
                .collect()
        });
        let unit = 1i128 << (trial + 18);
        let at = |[i, j, k]: [usize; 3]| {
            let w = unit * (1 + (i > degree[0]) as i128);
            [
                (i as i128 - trial as i128) * w,
                (j as i128 + 3) * w,
                -(k as i128) * w,
                w,
            ]
        };
        let row = |[a, b, c]: [usize; 3]| {
            (0..a).flat_map(move |i| (0..b).flat_map(move |j| (0..c).map(move |k| [i, j, k])))
        };
        let parent = WideNurbsVolume {
            id: format!("net-{trial}"),
            degrees: degree,
            knots,
            shape,
            controls: row(shape).map(at).collect(),
        };
        let cells = parent.extract_bezier().unwrap();
        assert_eq!(cells.len(), counts.iter().product::<usize>());
        for (index, cell) in row(counts).zip(cells) {
            assert_eq!(cell.parent_id, parent.id);
            assert_eq!(
                cell.domain,
                std::array::from_fn(|k| [parameter(k, index[k]), parameter(k, index[k] + 1)])
            );
            let original: Vec<_> = row(degree.map(|p| p + 1))
                .map(|start| at(std::array::from_fn(|k| index[k] * degree[k] + start[k])))
                .collect();
            let factor = original.iter().flatten().fold(0_i128, |a, b| a.gcd(b));
            let expected: Vec<_> = original
                .into_iter()
                .map(|p| p.map(|q| q / factor))
                .collect();
            assert_eq!(cell.block.controls, expected);
        }
        let mut bad = parent;
        bad.controls[0][3] = 0;
        assert_eq!(bad.extract_bezier(), Err(E::NonPositiveWeight));
    }
}

#[test]
fn seeded_exact_elevation_matches_bernstein_binomial_identity() {
    use num_bigint::BigInt;
    use num_integer::Integer;
    fn choose(n: usize, k: usize) -> i64 {
        if k > n {
            return 0;
        }
        (0..k).fold(1, |a, j| a * (n - j) as i64 / (j + 1) as i64)
    }
    let mut seed = 0x1437_0005u64;
    let mut next = || {
        seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1);
        (seed >> 31) as i64
    };
    for trial in 0..50usize {
        let p = trial % 5;
        let n = p + 1 + (next() as usize % 11);
        let ctrl: Vec<[Q; 2]> = (0..=p)
            .map(|_| {
                std::array::from_fn(|j| {
                    let x = (BigInt::from(next() - i64::from(i32::MAX)) << (6 * trial)) + next();
                    Q::new(
                        x,
                        if j == 0 {
                            1.into()
                        } else {
                            (1 + next() % 911).into()
                        },
                    )
                })
            })
            .collect();
        let elevated = bezier::elevate(&ctrl, n).unwrap();
        for (i, row) in elevated.iter().enumerate() {
            for j in 0..2 {
                let expected: Q = (0..=p.min(i))
                    .map(|k| {
                        &ctrl[k][j]
                            * Q::new(
                                (choose(p, k) * choose(n - p, i - k)).into(),
                                choose(n, i).into(),
                            )
                    })
                    .sum();
                assert_eq!(row[j], expected);
                assert!(row[j].denom() > &BigInt::zero());
                assert!(row[j].numer().gcd(row[j].denom()).is_one());
            }
        }
        if p > 0 {
            assert!(bezier::elevate(&ctrl, p - 1).is_err());
        }
    }
}
