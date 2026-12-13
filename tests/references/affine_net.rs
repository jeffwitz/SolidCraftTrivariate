//! A degree-n Bernstein line is quadratic iff its third differences vanish.
pub fn obstruction(d: [usize; 3], net: &[[i64; 4]]) -> Option<(usize, usize, usize, i128)> {
    let n = d.map(|p| p + 1);
    assert_eq!(net.len(), n.iter().product::<usize>());
    for (axis, stride) in [n[1] * n[2], n[2], 1].into_iter().enumerate() {
        for j in 0..net.len() {
            if (j / stride) % n[axis] + 3 >= n[axis] {
                continue;
            }
            for c in 0..4 {
                let v = |i: usize| i128::from(net[j + i * stride][c]);
                let delta = v(3) - 3 * v(2) + 3 * v(1) - v(0);
                if delta != 0 {
                    return Some((axis, j, c, delta));
                }
            }
        }
    }
    None
}
