//! The cubic controls of (t W, W), W = 1 + c t², go backwards at
//! the middle for c > 3, but the parameter on the segment is exactly t.
use super::*;

fn cube(c: i64, shift: [i64; 3], scale: i64, turn: usize) -> NurbsBody {
    let mut parent = slab("affine", [0, 1], [(0, 1), (1, 2), (1, 1)]);
    parent.degrees[1] = 3;
    parent.shape[1] = 4;
    parent.knots[1] = [vec![r(0, 1); 4], vec![r(1, 1); 4]].concat();
    parent.controls.clear();
    for i in 0..2 {
        // Three times the cubic Bernstein coefficients of t+c t³ and 1+c t².
        for (y, w) in [(0, 3), (1, 3), (2, 3 + c), (3 + 3 * c, 3 + 3 * c)] {
            for k in 0..2 {
                let mut p = [i * w, y, k * w];
                p.rotate_left(turn);
                let [x, y, z] = std::array::from_fn(|j| shift[j] * w + scale * p[j]);
                parent.controls.push([x, y, z, w]);
            }
        }
    }
    one_parent_body(parent)
}

#[test]
fn exact_affine_gauge_with_reversing_controls() {
    let mut seed = 0x712f_u64;
    for i in 0..50 {
        seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1);
        let c = 4 + 16 * i + (seed >> 60) as i64;
        for body in [
            cube(c, [0; 3], 1, 0),
            cube(c, [7, -3, 11], 2 + i, 1 + (i % 2) as usize),
        ] {
            body.validate_structure().unwrap();
            let original = body.clone();
            let step = body.export_step_split_edges().unwrap();
            assert_eq!(step.matches("EDGE_CURVE(").count(), 12);
            assert_eq!(body, original);
        }
    }
}

#[test]
fn a_true_reversal_with_interior_controls_is_not_an_affine_gauge() {
    // The projected controls remain in [0,1] but nearly all the weight
    // is on the two reversed middle values. The derivative at 1/2 is negative.
    for turn in 0..3 {
        let mut body = cube(5, [0; 3], 1, turn);
        let y = (4 - turn) % 3;
        for (i, p) in body.parents[0].controls.iter_mut().enumerate() {
            let (n, d) = [(0, 1), (9, 10), (1, 10), (1, 1)][(i / 2) % 4];
            for k in 0..3 {
                p[k] = if k == y { n } else { p[k] / p[3] * d };
            }
            p[3] = d;
        }
        let original = body.clone();
        assert!(body
            .export_step_split_edges()
            .unwrap_err()
            .contains("backtrack"));
        assert_eq!(body, original);
    }
}
