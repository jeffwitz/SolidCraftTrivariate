use super::{Gauge, ShellFace};
use crate::exact::bezier::{evaluate_tensor, Q};

fn surface(axis: usize, base: [i64; 2], seed: i64, moved: bool) -> ShellFace {
    let mut degrees = [2; 2];
    degrees[axis] = 1;
    let mut controls = Vec::new();
    for i in 0..=degrees[0] {
        for j in 0..=degrees[1] {
            let k = [i, j][axis];
            let t = [i, j][1 - axis] as i64;
            let w = base[k] * (1 + ((seed + t * 3 + k as i64) % 5));
            let [x, y, z] = [k as i64 + 1, t - 1, seed - k as i64 * t];
            let p = if moved {
                [-2 * y - 17, 2 * x + 8, 2 * z - 3]
            } else {
                [x, y, z]
            };
            controls.push([p[0] * w, p[1] * w, p[2] * w, w]);
        }
    }
    ShellFace {
        degrees,
        controls,
        feature: String::new(),
        block: String::new(),
        side: String::new(),
        loop_edges: vec![],
        loop_sides: vec![],
        same_sense: true,
        knots: None,
    }
}

fn verify(face: &ShellFace, axis: usize) {
    let max = face.controls.iter().map(|p| p[3]).max().unwrap();
    let gauge = Gauge::for_face(face, max);
    let divide = |p: [i64; 4], d: i64| p.map(|n| Q::new(n.into(), d.into()));
    let original: Vec<_> = face.controls.iter().map(|&p| divide(p, 1)).collect();
    let scaled: Vec<_> = face
        .controls
        .iter()
        .enumerate()
        .map(|(i, &p)| {
            let n = face.degrees[1] + 1;
            let d = gauge.divisor(i / n, i % n);
            assert_eq!(gauge.weight(i / n, i % n, p[3]), p[3] as f64 / d as f64);
            divide(p, d)
        })
        .collect();
    let a = Q::from_integer(gauge.divisor(0, 0).into());
    let b = Q::from_integer(gauge.divisor(face.degrees[0], face.degrees[1]).into());
    assert_ne!(a, b);
    let deg = [face.degrees[0], face.degrees[1], 0];
    // Compare every homogeneous component after clearing the linear
    // denominator. Two ruling values and three transverse values determine
    // the bidegree (1,2) polynomial, including the cross terms.
    for i in [1, 3] {
        for j in [0, 2, 4] {
            let mut s = [
                Q::new(j.into(), 4.into()),
                Q::new(j.into(), 4.into()),
                Q::from_integer(0.into()),
            ];
            s[axis] = Q::new(i.into(), 4.into());
            let denom = &b * (Q::from_integer(1.into()) - &s[axis]) + &a * &s[axis];
            let mut t = s.clone();
            t[axis] = &a * &s[axis] / &denom;
            let p = evaluate_tensor(deg, &original, &t).unwrap().0;
            let q = evaluate_tensor(deg, &scaled, &s).unwrap().0;
            assert_eq!(p.map(|x| x * &denom), q.map(|x| x * &a * &b));
        }
    }
}

#[test]
fn exact_identity_under_reversal_transposition_and_similarity() {
    let mut state = 0x9a1152u64;
    for i in 0..50 {
        state = state.wrapping_mul(6364136223846793005).wrapping_add(1);
        let mut weights = [1 + (state % 3) as i64, (17 + i as i64) << 27];
        if i % 4 >= 2 {
            weights.reverse()
        }
        let [a, b] = weights;
        let segment = [[a, -a, 3 * a, a], [-2 * b, 4 * b, b, b]];
        assert!(super::balance_segment(&segment));
        assert!(!super::balance_segment(&[
            segment[0], segment[0], segment[1]
        ]));
        for moved in [false, true] {
            verify(&surface(i % 2, weights, i as i64, moved), i % 2);
        }
    }
}

#[test]
fn threshold_mixed_rails_and_explicit_knots_keep_the_original_gauge() {
    assert!(!super::balance_segment(&[[0, 0, 0, 1], [1, 1, 1, 1 << 26]]));
    for axis in 0..2 {
        let mut f = surface(axis, [1, 1], 1, false);
        let n = f.degrees[1] + 1;
        for (i, p) in f.controls.iter_mut().enumerate() {
            *p = p.map(|x| x / p[3]);
            if [i / n, i % n][axis] == 1 {
                *p = p.map(|x| x << 26)
            }
        }
        let unchanged = |f: &ShellFace| {
            let max = f.controls.iter().map(|p| p[3]).max().unwrap();
            let gauge = Gauge::for_face(f, max);
            for i in 0..f.controls.len() {
                assert_eq!(gauge.divisor(i / n, i % n), max)
            }
        };
        unchanged(&f);
        let last = f.controls.last_mut().unwrap();
        *last = last.map(|x| 2 * x);
        unchanged(&f);
        let mut f = surface(axis, [1, 1 << 36], 1, false);
        f.knots = Some(f.degrees.map(|deg| {
            [
                vec![crate::constraint_system::Ratio::new(0, 1).unwrap(); deg + 1],
                vec![crate::constraint_system::Ratio::new(1, 1).unwrap(); deg + 1],
            ]
            .concat()
        }));
        unchanged(&f);
    }
}
