//! Exercise the fit directly, including cases for which the first grid would fit.
use super::lattice::{fit, grid};
use super::*;
use crate::{json::parse, section_patches::regular_section, stations::path::arc};

fn rect(scale: i64) -> RegularSection {
    let (a, b) = (3 * scale, 5 * scale);
    let j=parse(&format!(r#"{{"family":"sketch_layers_v2","base_operation_id":"s","outer":{{"id":"ring","entity_ids":["a","b","c","d"],"vertices":[[0,0],[{a},0],[{a},{b}],[0,{b}]]}},"height_mm":1,"operations":[]}}"#)).unwrap();
    regular_section(&j).unwrap()
}

// Evaluate a polynomial in closed form. Recover the middle control of an
// arbitrary restriction from the value at its physical midpoint.
fn value(c: &[Station], t: Q) -> Station {
    let s = Q::one() - &t;
    if c.len() == 2 {
        return from_fn(|k| &s * &c[0][k] + &t * &c[1][k]);
    }
    from_fn(|k| s.pow(2) * &c[0][k] + n(2) * &s * &t * &c[1][k] + t.pow(2) * &c[2][k])
}
fn check_grid(columns: &[Station], m: usize, grid: &Q) {
    let at = |i: usize| value(columns, Q::new(num_bigint::BigInt::from(i), (2 * m).into()));
    for i in 0..m {
        let (p, q, r) = (at(2 * i), at(2 * i + 1), at(2 * i + 2));
        for k in 0..12 {
            let middle = n(2) * &q[k] - (&p[k] + &r[k]) / n(2);
            for v in [&p[k], &middle, &r[k]] {
                assert!((v * grid).is_integer())
            }
        }
    }
}

#[test]
fn fifty_common_grids_preserve_all_restrictions_and_physical_turns() {
    for scale in [1, 2] {
        let section = rect(scale);
        let mut frame = Frame::default();
        if scale != 1 {
            frame.axes.rotate_left(1);
            frame.origin = [-7, 1, 16].map(n)
        }
        let mut seed = 0x5ca1e_u64;
        let bounds = from_fn(|i| rigid::support(&section, i));
        let sizes = rigid::sizes(&section);
        for i in 0..50 {
            seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1);
            let tangent =
                n(100_000_000_001 + (seed % 700_000_000_000) as i64) / n(1_000_000_000_000);
            let r = n((11 + i) * scale);
            let l = n(14 * scale);
            let mut f = frame.clone();
            let mut ideal = vec![
                rigid::straight(&mut f, l.clone()).unwrap(),
                arc(&section, &mut f, &[n(1), n(0)], &r, &tangent).unwrap(),
            ];
            let counts = ideal
                .iter()
                .map(|p| rigid::partition(p, sizes.as_ref()).0)
                .collect::<Vec<_>>();
            let g = grid(&section, &ideal, &counts).unwrap();
            let actual = fit(&section, &ideal).unwrap();
            assert_eq!(actual[0].last(), actual[1].first());
            if i == 0 {
                let mut sheared = actual.clone();
                sheared[0][1][8] += n(100 * scale);
                assert!(!perturb::qualified(&section, &ideal, &sheared, &bounds));
                assert!(perturb::qualified(
                    &section,
                    &ideal[..1],
                    &actual[..1],
                    &bounds
                ));
            }
            // Exercise a straight continuation in the same gauge as the bend.
            let mut tail = rigid::straight(&mut f, l.clone()).unwrap();
            let w = &ideal[1].columns[2][11];
            for value in tail.columns.iter_mut().flatten() {
                *value *= w;
            }
            ideal.push(tail);
            let chain = fit(&section, &ideal).unwrap();
            assert_eq!(chain[1].last(), chain[2].first());
            for k in (0..8).chain([11]) {
                assert_eq!(chain[2][0][k], chain[2][1][k]);
            }
            for (p, &m) in actual.iter().zip(&counts) {
                check_grid(p, m, &g)
            }
            let error = bound(&ideal[1].columns, &actual[1], &bounds);
            assert!(error <= n(1) / n(100_000));
            // Independent analytic cylindrical coordinates about the prescribed axis.
            for u in [Q::zero(), n(2) / n(5), Q::one()] {
                let a = &tangent * &u;
                let m = value(&actual[1], u);
                let (x, y) = (n(3 * scale), n(5 * scale));
                let rho = &r - &x;
                let local = [
                    &r - &rho * (n(1) - a.pow(2)) / (n(1) + a.pow(2)),
                    y.clone(),
                    &l + rho * n(2) * &a / (n(1) + a.pow(2)),
                ];
                let got = at(&m, &x, &y);
                let distance = (0..3)
                    .map(|d| {
                        let wanted = &frame.origin[d]
                            + (0..3).map(|j| &frame.axes[j][d] * &local[j]).sum::<Q>();
                        (&got[d] / &m[11] - wanted).abs()
                    })
                    .sum::<Q>();
                assert!(distance <= error);
            }
        }
    }
}
#[test]
fn no_integral_grid_refuses_without_changing_the_section() {
    let section = rect(1);
    let before = section.unit_prism().to_json();
    let mut f = Frame::default();
    f.origin[0] = n(i64::MAX);
    let part = rigid::straight(&mut f, n(4)).unwrap();
    assert!(fit(&section, &[part]).unwrap_err().contains("exceeds i64"));
    assert_eq!(before, section.unit_prism().to_json());
}
