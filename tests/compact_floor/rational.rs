//! Free-form regression. Replace one straight rail in a public sharp body
//! with a cubic chain, integrated independently from (-1+h², 2h).
use super::*;

pub(super) fn swept(b: &WideNurbsBody, n: i128, perturb: bool) -> WideNurbsBody {
    let denom = 9 * n * n - 3;
    let (mut x, mut y) = (50 * denom, 30 * denom);
    let mut rail = vec![[x, y]];
    for (a, b) in [(0, 1), (1, -1), (-1, 0)] {
        for (u, v) in [(a, a), (a, b), (b, b)] {
            x -= 30 * (n * n - u * v);
            y += 30 * (u + v) * n;
            rail.push([x, y]);
        }
    }
    assert_eq!(rail.last(), Some(&[20 * denom, 30 * denom]));
    if perturb {
        rail[1][0] += 1;
    }
    replace(b, 3, &rail, denom, [1, 1])
}

// A genuine rational quadratic chain with three arcs and two non-collinear interior tangents.
// Adjacent endpoint tangents are rational multiples of Pythagorean
// directions. Elevating a polynomial cubic cannot produce these weights.
pub(super) fn conics(b: &WideNurbsBody, n: i128) -> WideNurbsBody {
    let (a, t, h) = (n * n - 1, 2 * n, n * n + 1);
    let denom = 2 * h + 4 * a;
    let (mut x, mut y) = (50 * denom, 30 * denom);
    let mut rail = vec![[x, y]];
    for (dx, dy) in [(h, 0), (a, t), (a, t), (a, -t), (a, -t), (h, 0)] {
        x -= 30 * dx;
        y += 30 * dy;
        rail.push([x, y]);
    }
    assert_eq!(rail.last(), Some(&[20 * denom, 30 * denom]));
    replace(b, 2, &rail, denom, [h, h + 1])
}

fn replace(
    b: &WideNurbsBody,
    degree: usize,
    rail: &[[i128; 2]],
    denom: i128,
    weights: [i128; 2],
) -> WideNurbsBody {
    let mut out = b.clone();
    let last = (rail.len() - 1) as i128;
    let mut count = 0;
    for p in &mut out.parents {
        if p.shape != [2; 3] {
            continue;
        }
        let Some(side) = (0..2).find(|j| {
            let [x, y, _, w] = p.controls[2 * j];
            let [a, b, _, v] = p.controls[2 * j + 4];
            x == 50 * w && y == 30 * w && a == 20 * v && b == 30 * v
        }) else {
            continue;
        };
        count += 1;
        let old = std::mem::take(&mut p.controls);
        for (i, &[x, y]) in rail.iter().enumerate() {
            let i = i as i128;
            for j in 0..4 {
                let mut h =
                    std::array::from_fn(|k| ((last - i) * old[j][k] + i * old[j + 4][k]) * denom);
                if j / 2 == side {
                    h[0] = x * last * old[j][3];
                    h[1] = y * last * old[j][3];
                    h = h.map(|v| v * weights[i as usize % 2]);
                } else {
                    h = h.map(|v| v * weights[0]);
                }
                p.controls.push(h);
            }
        }
        p.shape[0] = rail.len();
        p.degrees[0] = degree;
        p.knots[0] = vec![rat(0, 1); degree + 1];
        p.knots[0].extend(vec![rat(1, 3); degree]);
        p.knots[0].extend(vec![rat(2, 3); degree]);
        p.knots[0].extend(vec![rat(1, 1); degree + 1]);
    }
    assert_eq!(count, 2);
    out.validate_structure().unwrap();
    out.validate_interface_orientation().unwrap();
    out
}

fn verify_rail(
    input: &WideNurbsBody,
    out: &WideNurbsBody,
    scale: i128,
    axis: usize,
    shift: [i128; 3],
    slope: i128,
) {
    assert_eq!(out.interfaces, input.interfaces);
    assert_eq!(out.parents.len(), input.parents.len());
    let mut seen = 0;
    for f in &out.boundary_regions {
        if f.feature != "feature/round/floor-round" {
            continue;
        }
        let a = &f.region;
        let src = input.parents.iter().find(|p| p.id == a.parent_id).unwrap();
        if src.degrees[0] != 3 {
            continue;
        }
        let p = out.parents.iter().find(|p| p.id == a.parent_id).unwrap();
        seen += 1;
        for i in 0..=12 {
            let t = rat(i, 12);
            let low = a.axis == 2;
            let one = rat(1, 1);
            let original = src
                .evaluate([
                    t,
                    rat(i128::from(!low), 1),
                    if low { one } else { a.domain[1][0] },
                ])
                .unwrap();
            let [x, y, _] = std::array::from_fn(|j| original.point[(j + axis) % 3].clone());
            let tx = &original.derivatives[0][axis];
            let ty = &original.derivatives[0][(1 + axis) % 3];
            let q = |x: i128| num_rational::BigRational::from_integer(x.into());
            let radius = q(scale) + (&x - q(35 * scale + shift[0])) * q(slope) / q(40);
            for u in [a.domain[1][0], mean(a.domain[1]), a.domain[1][1]] {
                let v = if low { [t, u, one] } else { [t, one, u] };
                let pos = p.evaluate(v).unwrap().point;
                let dx = &pos[axis] - &x;
                let dy = &pos[(1 + axis) % 3] - &y;
                let h = &pos[(2 + axis) % 3] - q(4 * scale + shift[2]);
                assert_eq!(&dx * tx + &dy * ty, q(0));
                assert!(&dy * tx - &dx * ty >= q(0));
                let dist = &dx * &dx + &dy * &dy;
                assert!(h >= q(0) && h <= radius && dist <= &radius * &radius);
                // Square only after checking the branch of the meridian.
                let lhs = &dist + (&h - &radius) * (&h - &radius);
                assert_eq!(&lhs * &lhs, q(4) * &radius * &radius * dist);
            }
        }
    }
    assert_eq!(seen, 2);
}
fn trial(mut b: WideNurbsBody, scale: i128, axis: usize, shift: [i128; 3], slope: i128) {
    let mut law = FloorRadius {
        radius: rat(scale, 1),
        origin: [rat(0, 1); 3],
        gradient: [rat(0, 1); 3],
    };
    law.gradient[axis] = rat(slope, 40);
    law.origin[axis] = rat(35 * scale + shift[0], 1);
    for p in &mut b.parents {
        for h in &mut p.controls {
            let g = *h;
            for j in 0..3 {
                h[(j + axis) % 3] = g[j] * scale + shift[j] * g[3];
            }
        }
    }
    b.parents.reverse();
    let out = round_floor_varying(&b, FLOOR, "round", law).unwrap();
    verify_rail(&b, &out, scale, axis, shift, slope);
}
#[test]
fn public_free_form_rail() {
    let b = source(None);
    let curve = swept(&b, 10, false);
    trial(curve.clone(), 1, 0, [0; 3], 1);
    trial(curve.clone(), 3, 2, [-14, 3, 7], 1);
    trial(curve, 1, 0, [0; 3], 0);
    let other = swept(&b, 10, true);
    let before = other.to_json();
    assert_eq!(
        round_floor_varying(&other, FLOOR, "round", slope()).unwrap_err(),
        "no exact positive rational normal on the rail"
    );
    assert_eq!(before, other.to_json());
}
#[test]
fn generated_free_form_rail() {
    let b = source(None);
    let mut seed = 20261228u64;
    let mut next = || {
        seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1);
        (seed >> 32) as i128
    };
    for _ in 0..50 {
        let c = swept(&b, 10 + next() % 6, false);
        trial(
            c,
            1 + next() % 3,
            (next() % 3) as usize,
            std::array::from_fn(|_| next() % 101 - 50),
            if next() % 2 == 0 { 1 } else { -1 },
        );
    }
}
