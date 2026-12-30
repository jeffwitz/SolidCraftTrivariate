//! Gram matrix of the three physical basis derivatives per control.
//! Reduce quadrature in cache-sized tiles and compensate between them.
//! Only the scalar lower triangle is read, including the diagonal blocks.

use super::Vector;
use crate::solve::accumulate;
use faer::{
    linalg::matmul::triangular::{matmul, BlockStructure::*},
    Accum, Mat, Par,
};

// Storage layout only. The integration rule supplies all abscissae and weights.
const TILE: usize = 64;
pub(super) struct Gram {
    g: Mat<f64>,
    tmp: Mat<f64>,
    result: Mat<f64>,
    lost: Mat<f64>,
    used: usize,
}

impl Gram {
    pub fn new(count: usize) -> Self {
        let n = 3 * count;
        Self {
            g: Mat::zeros(n, TILE),
            tmp: Mat::zeros(n, n),
            result: Mat::zeros(n, n),
            lost: Mat::zeros(n, n),
            used: 0,
        }
    }

    pub fn extend(&mut self, values: &[Vector], w: f64) {
        let root = w.sqrt();
        let col = self.g.col_as_slice_mut(self.used);
        for (d, x) in col.chunks_exact_mut(3).zip(values) {
            for i in 0..3 {
                d[i] = x[i] * root;
            }
        }
        self.used += 1;
        if self.used == self.g.ncols() {
            self.flush();
        }
    }

    fn flush(&mut self) {
        if self.used == 0 {
            return;
        }
        let g = self.g.as_ref().subcols(0, self.used);
        matmul(
            self.tmp.as_mut(),
            TriangularLower,
            Accum::Replace,
            g,
            Rectangular,
            g.transpose(),
            Rectangular,
            1.,
            Par::Seq,
        );
        for j in 0..self.tmp.ncols() {
            let w = &self.tmp.col_as_slice(j)[j..];
            let out = &mut self.result.col_as_slice_mut(j)[j..];
            let lost = &mut self.lost.col_as_slice_mut(j)[j..];
            for ((x, y), z) in out.iter_mut().zip(lost).zip(w) {
                accumulate(x, y, *z);
            }
        }
        self.used = 0;
    }

    pub fn finish(mut self) -> Mat<f64> {
        self.flush();
        self.result
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn exact_integer_products_across_partial_and_complete_tiles() {
        let mut seed = 0x5ca1_3b9e_u32;
        for n in [1, TILE - 1, TILE, TILE + 1, 2 * TILE + 5] {
            for points in 1..=10 {
                let mut g = Gram::new(points);
                let mut expected = vec![vec![0_i64; 3 * points]; 3 * points];
                for j in 0..n {
                    let mut next = || {
                        seed = seed.wrapping_mul(1664525).wrapping_add(1013904223);
                        (i64::from(seed % 101) - 50) as f64
                    };
                    let values = (0..points)
                        .map(|_| [next(), next(), next()])
                        .collect::<Vec<_>>();
                    let w = (1 + j as i64 % 8).pow(2);
                    g.extend(&values, w as f64);
                    for (r, a) in values.iter().flatten().enumerate() {
                        for (c, b) in values.iter().flatten().enumerate() {
                            expected[r][c] += w * (*a as i64) * (*b as i64);
                        }
                    }
                }
                let m = g.finish();
                for (i, row) in expected.iter().enumerate() {
                    for (j, &val) in row.iter().enumerate().take(i + 1) {
                        assert_eq!(m[(i, j)], val as f64);
                    }
                }
            }
        }
    }
}
