use num_rational::BigRational as Q;
use num_traits::{One, Zero};
use solidcraft_trivariate::{
    embedded_edge_templates::{
        prepare_collar, prepare_t1, prepare_t2, CellRole, Point, PreparedSection, Quad,
        TemplateError as E,
    },
    exact::planar,
};
use std::collections::BTreeSet;

fn r(n: i64, d: i64) -> Q {
    Q::new(n.into(), d.into())
}
fn p(x: i64, y: i64) -> Point {
    [r(x, 1), r(y, 1)]
}
fn unit() -> Quad {
    [p(1, 1), p(0, 1), p(0, 0), p(1, 0)]
}
fn pose(point: &Point, seed: usize) -> Point {
    let mut x = point.clone();
    for _ in 0..seed % 4 {
        x = [-&x[1], x[0].clone()];
    }
    let scale = r(1 + (seed % 5) as i64, 3);
    [
        &x[0] * &scale + r(seed as i64 - 17, 1),
        &x[1] * scale + r((seed * seed % 31) as i64 - 15, 1),
    ]
}
fn pose_quad(q: &Quad, seed: usize) -> Quad {
    q.each_ref().map(|x| pose(x, seed))
}
fn polygon_area(q: &[Point]) -> Q {
    (0..q.len())
        .map(|i| &q[i][0] * &q[(i + 1) % q.len()][1] - &q[i][1] * &q[(i + 1) % q.len()][0])
        .sum::<Q>()
        / r(2, 1)
}
fn area(q: &Quad) -> Q {
    polygon_area(q)
}

/// Independent exact convex clipping. This does not call the production
/// certificate or use its ray/placement predicates to infer coverage.
fn intersection_area(subject: &Quad, clip: &Quad) -> Q {
    let mut polygon = subject.to_vec();
    for i in 0..4 {
        if polygon.is_empty() {
            return Q::zero();
        }
        let (a, b) = (&clip[i], &clip[(i + 1) % 4]);
        let side =
            |p: &Point| (&b[0] - &a[0]) * (&p[1] - &a[1]) - (&b[1] - &a[1]) * (&p[0] - &a[0]);
        let mut result = Vec::new();
        for j in 0..polygon.len() {
            let (p, q) = (&polygon[j], &polygon[(j + 1) % polygon.len()]);
            let (dp, dq) = (side(p), side(q));
            let (inside_p, inside_q) = (dp >= Q::zero(), dq >= Q::zero());
            if inside_p != inside_q {
                let t = &dp / (&dp - &dq);
                result.push(std::array::from_fn(|axis| {
                    &p[axis] + &t * (&q[axis] - &p[axis])
                }));
            }
            if inside_q {
                result.push(q.clone());
            }
        }
        polygon = result;
    }
    polygon_area(&polygon)
}

fn owners_cover_cell(
    cell: &solidcraft_trivariate::embedded_edge_templates::TemplateCell,
    source: &[Quad],
) -> bool {
    let owners: BTreeSet<_> = cell.source_owners.iter().copied().collect();
    if owners.is_empty()
        || owners.len() != cell.source_owners.len()
        || owners.iter().any(|&i| i >= source.len())
    {
        return false;
    }
    // Source interiors are disjoint. Exact area equality proves containment
    // in the declared union, including the portions across an old cell edge.
    owners
        .iter()
        .map(|&i| intersection_area(&cell.quad, &source[i]))
        .sum::<Q>()
        == area(&cell.quad)
}
fn incidence(plan: &PreparedSection, point: &Point) -> usize {
    plan.cells.iter().filter(|c| c.quad.contains(point)).count()
}
fn assert_covariance(first: &PreparedSection, second: &PreparedSection, seed: usize) {
    assert_eq!(first.cells.len(), second.cells.len());
    for (a, b) in first.cells.iter().zip(&second.cells) {
        assert_eq!(pose_quad(&a.quad, seed), b.quad);
        assert_eq!(a.source_owners, b.source_owners);
        assert_eq!(a.role, b.role);
    }
    for (a, b) in first.folds.iter().zip(&second.folds) {
        assert_eq!(a.cells, b.cells);
        assert_eq!(a.source_corner, b.source_corner);
        assert_eq!(pose(&a.corner, seed), b.corner);
        assert_eq!(a.inner.each_ref().map(|p| pose(p, seed)), b.inner);
        assert_eq!(a.outer.each_ref().map(|p| pose(p, seed)), b.outer);
    }
    let scale = r(1 + (seed % 5) as i64, 3);
    assert_eq!(
        &first.certificate.source_area * &scale * &scale,
        second.certificate.source_area
    );
    assert_eq!(
        &first.certificate.minimum_corner_determinant * &scale * &scale,
        second.certificate.minimum_corner_determinant
    );
}
fn assert_isolated(plan: &PreparedSection, source: &[Quad]) {
    let vertices: BTreeSet<_> = source.iter().flat_map(|q| q.iter()).collect();
    for fold in &plan.folds {
        for &cell in &fold.cells {
            let q = &plan.cells[cell].quad;
            for other in &vertices {
                if **other == fold.corner {
                    continue;
                }
                assert!(
                    !(0..4).all(|i| planar::orient(&q[i], &q[(i + 1) % 4], other) >= Q::zero()),
                    "fold contains another original vertex: {other:?}"
                );
            }
        }
    }
}

#[test]
fn fifty_non_affine_quads_and_their_poses_admit_t1_and_t2() {
    for seed in 0..50 {
        let mut source = unit();
        let (e, d) = (r((seed % 5) as i64, 100), r((seed % 7) as i64, 100));
        source[0] = [Q::one() + &e, Q::one() + &d];
        let expected = Q::one() + (&e + &d) / r(2, 1);
        let alpha = r(1, 4) + r((seed % 5) as i64, 100);
        let beta = r(2, 3) + r((seed % 7) as i64, 100);
        let gamma = r(1, 8) + r((seed % 5) as i64, 40);
        let corner = seed % 4;
        let t1 = prepare_t1(&source, corner, &alpha, &beta, &[]).unwrap();
        assert_eq!(t1.cells.len(), 5);
        assert_eq!(t1.folds.len(), 1);
        assert_eq!(t1.certificate.result_area, expected);
        assert_eq!(incidence(&t1, &source[corner]), 2);
        assert_eq!(incidence(&t1, &source[(corner + 2) % 4]), 3);
        assert_isolated(&t1, std::slice::from_ref(&source));
        let t2 = prepare_t2(&source, &gamma, &[]).unwrap();
        assert_eq!(t2.cells.len(), 9);
        assert_eq!(t2.folds.len(), 4);
        assert_eq!(t2.certificate.result_area, expected);
        assert_isolated(&t2, std::slice::from_ref(&source));
        for fold in &t2.folds {
            assert_eq!(incidence(&t2, &fold.corner), 2);
            assert_eq!(
                fold.inner[1],
                planar::lerp(&fold.inner[0], &fold.inner[2], &r(1, 2))
            );
        }
        let moved = pose_quad(&source, seed);
        assert_covariance(
            &t1,
            &prepare_t1(&moved, corner, &alpha, &beta, &[]).unwrap(),
            seed,
        );
        assert_covariance(&t2, &prepare_t2(&moved, &gamma, &[]).unwrap(), seed);
    }
}

#[test]
fn independent_reference_area_formulas_match_fifty_parameter_choices() {
    for k in 1..=50 {
        let a = r(k, 101);
        let b = &a + (Q::one() - &a) * r((k % 7) + 1, 9);
        let plan = prepare_t1(&unit(), 0, &a, &b, &[]).unwrap();
        let f = (Q::one() - &b) * (Q::one() + &b - r(2, 1) * &a) / r(2, 1);
        let g = &a * (r(2, 1) - &b) / r(2, 1);
        assert_eq!(
            plan.cells.iter().map(|c| area(&c.quad)).collect::<Vec<_>>(),
            vec![f.clone(), f, g.clone(), g, &b * (&b - &a)]
        );
        let gamma = r(k, 103);
        let plan = prepare_t2(&unit(), &gamma, &[]).unwrap();
        let core = r(2, 1) * &gamma * &gamma;
        for c in &plan.cells[..8] {
            assert_eq!(area(&c.quad), (Q::one() - &core) / r(8, 1));
        }
        assert_eq!(area(&plan.cells[8].quad), core);
    }
}

fn fan(seed: usize) -> Vec<Quad> {
    let count = 2 + seed % 5;
    let quarters = if seed % 2 == 0 { 1 } else { 3 };
    let rays: Vec<_> = (0..=count)
        .map(|i| {
            let n = quarters * i;
            let turns = n / count;
            let t = r((n % count) as i64, count as i64);
            let denominator = Q::one() + &t * &t;
            let mut point = [
                (Q::one() - &t * &t) / &denominator,
                r(2, 1) * &t / denominator,
            ];
            for _ in 0..turns {
                point = [-&point[1], point[0].clone()];
            }
            let length = Q::one() + r(((seed + i) % 3) as i64, 10);
            point.map(|x| x * &length)
        })
        .collect();
    rays.windows(2)
        .map(|w| {
            [
                p(0, 0),
                w[0].clone(),
                std::array::from_fn(|a| &w[0][a] + &w[1][a]),
                w[1].clone(),
            ]
        })
        .collect()
}

#[test]
fn fifty_convex_and_reentrant_fans_and_their_poses_admit_the_collar() {
    let mut crossed_source_boundaries = 0;
    for seed in 0..50 {
        let source = fan(seed);
        for (i, quad) in source.iter().enumerate() {
            assert!(area(quad) > Q::zero());
            for other in &source[..i] {
                assert_eq!(intersection_area(quad, other), Q::zero());
            }
        }
        let fraction = r(1, 3) + r((seed % 5) as i64, 30);
        let plan = prepare_collar(&source, &fraction, &[]).unwrap();
        assert_eq!(plan.cells.len(), 2 * source.len() + 2);
        assert_eq!(plan.folds.len(), 1);
        assert_eq!(incidence(&plan, &p(0, 0)), 2);
        assert_eq!(
            plan.certificate.result_area,
            source.iter().map(area).sum::<Q>()
        );
        for (i, pair) in plan.cells[2..].chunks(2).enumerate() {
            for c in pair {
                assert!(owners_cover_cell(c, &source));
                assert!(c.source_owners.contains(&i));
                if intersection_area(&c.quad, &source[i]) < area(&c.quad) {
                    crossed_source_boundaries += 1;
                    let mut incomplete = c.clone();
                    incomplete.source_owners = vec![i];
                    assert!(!owners_cover_cell(&incomplete, &source));
                }
                assert_eq!(c.role, CellRole::Residual);
            }
        }
        let owners: BTreeSet<_> = plan.cells[..2]
            .iter()
            .flat_map(|c| c.source_owners.iter())
            .copied()
            .collect();
        assert_eq!(owners, (0..source.len()).collect());
        assert!(plan.cells.iter().all(|c| owners_cover_cell(c, &source)));
        assert_isolated(&plan, &source);
        let moved: Vec<_> = source.iter().map(|q| pose_quad(q, seed)).collect();
        let placed = prepare_collar(&moved, &fraction, &[]).unwrap();
        assert_covariance(&plan, &placed, seed);
        assert!(placed.cells.iter().all(|c| owners_cover_cell(c, &moved)));
    }
    assert!(
        crossed_source_boundaries > 0,
        "the witness must exercise a residual that needs multiple source owners"
    );
}

#[test]
fn protected_corners_and_near_misses_refuse_without_mutating_sources() {
    let source = unit();
    let copy = source.clone();
    assert!(matches!(
        prepare_t1(&source, 0, &r(1, 3), &r(2, 3), &[source[2].clone()]),
        Err(E::ChangedProtectedCorner {
            before: 1,
            after: 3,
            ..
        })
    ));
    assert!(matches!(
        prepare_t2(&source, &r(1, 4), &[source[0].clone()]),
        Err(E::ChangedProtectedCorner {
            before: 1,
            after: 2,
            ..
        })
    ));
    assert_eq!(
        prepare_t1(&source, 4, &r(1, 3), &r(2, 3), &[]),
        Err(E::InvalidCorner)
    );
    assert_eq!(
        prepare_t1(&source, 0, &r(2, 3), &r(1, 3), &[]),
        Err(E::InvalidParameter)
    );
    assert_eq!(prepare_t2(&source, &r(1, 2), &[]), Err(E::InvalidParameter));
    let invalid = [p(1, 1), p(0, 0), p(0, 1), p(1, 0)];
    assert!(matches!(
        prepare_t2(&invalid, &r(1, 4), &[]),
        Err(E::NonConvexSource { .. })
    ));
    assert_eq!(source, copy);
    let source = fan(3);
    let copy = source.clone();
    assert!(matches!(
        prepare_collar(&source, &r(1, 2), &[source[0][2].clone()]),
        Err(E::ChangedProtectedCorner {
            before: 1,
            after: 2,
            ..
        })
    ));
    assert_eq!(
        prepare_collar(&source, &r(1, 1), &[]),
        Err(E::InvalidParameter)
    );
    assert_eq!(
        prepare_collar(&source[..1], &r(1, 2), &[]),
        Err(E::InvalidFan)
    );
    let mut disconnected = source.clone();
    disconnected.swap(0, 1);
    assert_eq!(
        prepare_collar(&disconnected, &r(1, 2), &[]),
        Err(E::InvalidFan)
    );
    assert_eq!(
        prepare_collar(&vec![unit(); 65], &r(1, 2), &[]),
        Err(E::BudgetExceeded)
    );
    assert_eq!(source, copy);
}

#[test]
fn an_unrepresented_dividing_ray_is_not_silently_admitted() {
    // Independent exact reference counterexample: an open reentrant fan near
    // a full turn, with no represented ray satisfying all four strict signs.
    let source = vec![
        [p(0, 0), p(1, 0), p(1, 1), p(-3, 1)],
        [p(0, 0), p(-3, 1), p(-4, -1), p(-3, -1)],
        [p(0, 0), p(-3, -1), p(-1, -2), p(3, -1)],
    ];
    for q in &source {
        assert!(planar::quad_determinants(q).iter().all(|d| d > &Q::zero()));
    }
    let unchanged = source.clone();
    // Contract changed by the owner's integration of the wide-fan collar in
    // `main` (20ab20a, 2026-12-04): such a fan is admitted, but never
    // silently. The certificate names a stage that does not exist in the
    // historical collar, the area is preserved and the source is unchanged.
    let section = prepare_collar(&source, &r(1, 2), &[]).unwrap();
    let historical = "strict bilinear corner determinants, exact oriented boundary chain, simple source boundary of degree one";
    assert_ne!(section.certificate.method, historical);
    assert!(
        section.certificate.method.starts_with("new dividing ray")
            || section
                .certificate
                .method
                .starts_with("folded parallelograms"),
        "{}",
        section.certificate.method
    );
    assert_eq!(
        section.certificate.source_area,
        section.certificate.result_area
    );
    assert_eq!(
        section
            .cells
            .iter()
            .filter(|c| c.quad.contains(&source[0][0]))
            .count(),
        2
    );
    assert_eq!(source, unchanged);
}
