//! Sufficient positivity test for dense rational tensors. For each
//! parameter, W times the Cartesian derivative, divided by the degree,
//! is a Bernstein average of delta(X) - x * delta(W), where x is the
//! current Cartesian point. Its enclosure comes from all positive-weight
//! poles. Halving rescales a column by a positive factor. An inconclusive
//! enclosure falls through to the exact polynomial determinant.

use crate::exact::{
    outward::{half_lines, B},
    spline::MAX_DEGREE,
    vector::cross3_f64,
};
use std::array::from_fn;

type V = [B; 3];
type H = [B; 4];

fn det([a, b, c]: [V; 3]) -> B {
    a[0] * (b[1] * c[2] - b[2] * c[1])
        + a[1] * (b[2] * c[0] - b[0] * c[2])
        + a[2] * (b[0] * c[1] - b[1] * c[0])
}

fn merge(a: V, b: V) -> V {
    from_fn(|j| a[j].hull(b[j]))
}

fn point(h: H) -> Option<V> {
    let w = h[3];
    if !w.valid() || w.0 <= 0. {
        return None;
    }
    let r = B((1. / w.1).next_down(), (1. / w.0).next_up());
    let p: V = from_fn(|j| h[j] * r);
    p.iter().all(|b| b.valid()).then_some(p)
}

fn enclosed(h: &[H], shape: [usize; 3]) -> Option<[V; 3]> {
    let mut x = point(h[0])?;
    for &p in h.iter().skip(1) {
        x = merge(x, point(p)?);
    }
    Some(from_fn(|a| {
        let d = shape[a + 1..].iter().product::<usize>();
        let delta = |i: usize| {
            let dw = h[i + d][3] - h[i][3];
            from_fn(|j| h[i + d][j] - h[i][j] - x[j] * dw)
        };
        let mut col = delta(0);
        for i in 1..h.len() - d {
            if (i / d) % shape[a] + 1 < shape[a] {
                col = merge(col, delta(i));
            }
        }
        col
    }))
}

fn visit(h: &[H], shape: [usize; 3], depth: usize, fuel: &mut usize) -> bool {
    let Some(cols) = enclosed(h, shape) else {
        return false;
    };
    let d = det(cols);
    if !d.valid() || d.1 <= 0. {
        return false;
    }
    if d.0 > 0. {
        return true;
    }
    if *fuel == 0 || depth == 0 {
        return false;
    }
    *fuel -= 1;
    let a = depth % 3;
    let mut l = h.to_vec();
    let mut r = h.to_vec();
    half_lines(
        h,
        [&mut l, &mut r],
        shape[a],
        shape[a + 1..].iter().product(),
    );
    visit(&l, shape, depth - 1, fuel) && visit(&r, shape, depth - 1, fuel)
}

pub(crate) fn strict<C: Copy + Into<i128>>(d: [usize; 3], controls: &[[C; 4]]) -> bool {
    if d.iter().any(|&a| a == 0 || a > MAX_DEGREE) {
        return false;
    }
    let shape = d.map(|a| a + 1);
    if shape.iter().product::<usize>() != controls.len() {
        return false;
    }
    // i128 to binary64 rounds to a nearest representable value.
    let mut h: Vec<_> = controls
        .iter()
        .map(|p| {
            p.map(|x| {
                let b = x.into() as f64;
                B(b.next_down(), b.next_up())
            })
        })
        .collect();
    let Some(x0) = point(h[0]) else {
        return false;
    };
    let origin = x0.map(|v| B::point(v.mid()));
    // A rounded change of basis is only a suggestion. The outward
    // determinant certifies its orientation independently.
    let mut t = [[0.; 3]; 3];
    for a in 0..3 {
        let Some(x) = point(h[d[a] * shape[a + 1..].iter().product::<usize>()]) else {
            return false;
        };
        t[a] = from_fn(|k| (x[k] - origin[k]).mid());
    }
    let basis: [V; 3] = from_fn(|k| cross3_f64(t[(k + 1) % 3], t[(k + 2) % 3]).map(B::point));
    let sign = det(basis);
    if !sign.valid() || sign.0 <= 0. {
        return false;
    }
    for p in &mut h {
        let x: V = from_fn(|j| p[j] - origin[j] * p[3]);
        for (k, v) in basis.iter().enumerate() {
            p[k] = x[0] * v[0] + x[1] * v[1] + x[2] * v[2];
        }
    }
    visit(&h, shape, 18, &mut 512)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::exact::{spline_tensor::coordinates, tensor_jacobian::scaled_jacobian};
    use num_traits::Signed;

    #[test]
    fn oriented_interval_hulls_agree_with_exact_determinants() {
        let d = [3; 3];
        let mut seed = 0x726f6c6c_u64;
        let mut next = || {
            seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1);
            (seed >> 32) as i128
        };
        for j in 0..50 {
            let origin = [next(), next(), next()].map(|k| k - 2_000_000_000);
            let scale = 1 + next() % 41;
            let bends = [1 + next() % 3, 1 + next() % 5];
            let mut net: Vec<_> = coordinates([4; 3])
                .map(|at| {
                    let [u, v, w] = at.map(|a| a as i128);
                    let mut p = [32 * u + bends[0] * v * w, 32 * v, 32 * w + bends[1] * u * v];
                    p.rotate_left(j % 3);
                    let weight = 128 + u + v + w;
                    let [x, y, z] = from_fn(|k| (origin[k] + scale * p[k]) * weight);
                    [x, y, z, weight]
                })
                .collect();
            let (_, coeff) = scaled_jacobian(d, &net).unwrap();
            assert!(coeff.iter().all(Signed::is_positive));
            assert!(strict(d, &net));
            for h in &mut net {
                h.swap(0, 1);
            }
            assert!(!strict(d, &net));
            for h in &mut net {
                h[0] = h[1];
            }
            assert!(!strict(d, &net));
            net[0][3] = 0;
            assert!(!strict(d, &net));
        }
    }

    #[test]
    fn regular_corners_cannot_hide_a_fold_inside_a_span() {
        // The middle derivative control can flip the interval centre
        // without changing the positive end derivatives.
        let mut net: Vec<_> = coordinates([4; 3])
            .map(|[i, j, k]| [[0, 3, -2, 1][i], j as i64, k as i64, 1])
            .collect();
        assert!(!strict([3; 3], &net));
        net.pop();
        assert!(!strict([3; 3], &net));
        assert!(!strict([0; 3], &[] as &[[i64; 4]]));
    }
}
