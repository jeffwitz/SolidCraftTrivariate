//! Prove strict column dominance in one dual frame on the entire
//! reference prism. Piecewise positivity alone would miss overlap.
use super::*;
use crate::exact::{
    tensor_jacobian::{
        homogeneous_coordinate_derivative_numerator as gradient, TensorBernstein as Field,
    },
    vector::{cross3_q, dot3_q},
};

struct Change {
    along: [Field; 2],
    across: [Field; 2],
    negative: bool,
}
impl Change {
    fn new(q: &Quad, negative: bool) -> Result<Self> {
        let t = |k: usize| [&q[1][k] - &q[0][k], &q[3][k] - &q[2][k]];
        let y = |k: usize| [&q[2][k] - &q[0][k], &q[3][k] - &q[1][k]];
        // The determinant of the bilinear reference map is affine.
        for i in 0..2 {
            for j in 0..2 {
                let d = &t(0)[i] * &y(1)[j] - &t(1)[i] * &y(0)[j];
                if d.is_zero() || d.is_negative() != negative {
                    return Err("invalid section reference orientation");
                }
            }
        }
        let along = |k| Field::new([0, 0, 1], t(k).to_vec());
        let across = |k| Field::new([0, 1, 0], y(k).to_vec());
        Ok(Self {
            along: [along(0)?, along(1)?],
            across: [across(0)?, across(1)?],
            negative,
        })
    }
    fn columns(&self, p: &WideNurbsVolume, k: usize) -> Result<[Vec<Q>; 3]> {
        let grad = |i| {
            let (d, v) = gradient(p.degrees, &p.controls, k, i)?;
            Field::new(d, v)
        };
        let (t, y) = (grad(1)?, grad(2)?);
        let cofactor = |j: usize| -> Result<Vec<Q>> {
            let mut field = t.product(&self.across[j])?;
            field.add_signed(&y.product(&self.along[j])?, -1)?;
            if self.negative == (j == 1) {
                Ok(field.values.into_iter().map(|x| -x).collect())
            } else {
                Ok(field.values)
            }
        };
        Ok([grad(0)?.values, cofactor(1)?, cofactor(0)?])
    }
}
impl Section<'_> {
    pub(super) fn prove(
        &self,
        p: &WideNurbsVolume,
        q: &Quad,
        witnesses: &mut [bool; 2],
    ) -> Result<()> {
        let change = Change::new(q, self.upper[0] != self.upper[1])?;
        let edges: [Point; 3] = from_fn(|i| trihedral::origin_chord(self.source, (self.k + i) % 3));
        let dual: [Point; 3] = from_fn(|i| {
            let v = cross3_q(&edges[(i + 1) % 3], &edges[(i + 2) % 3]);
            if i > 0 && self.upper[i - 1] {
                v.map(|x| -x)
            } else {
                v
            }
        });
        // A common positive diagonal scaling of the output preserves
        // injectivity. Chord lengths remove the artificial aspect ratio
        // introduced by the dual basis on long, thin stock. Only exact
        // rational comparisons decide the proof, even for skew chords.
        let mut scales = [Q::one(), Q::one(), Q::one()];
        for (i, e) in edges.iter().enumerate() {
            scales[i] = crate::exact::polynomial::sqrt_enclosure(&dot3_q(e, e), 32)?.1;
            if !scales[i].is_positive() {
                return Err("zero section frame direction");
            }
        }
        let rows = [
            change.columns(p, 0)?,
            change.columns(p, 1)?,
            change.columns(p, 2)?,
        ];
        for j in 0..3 {
            for i in 0..rows[0][j].len() {
                let column = from_fn(|k| rows[k][j][i].clone());
                let d: Point = from_fn(|a| dot3_q(&dual[a], &column));
                let a = (j + 1) % 3;
                let b = (j + 2) % 3;
                witnesses[0] &= d[j] > d[a].abs() + d[b].abs();
                if witnesses[1] {
                    witnesses[1] =
                        &scales[j] * &d[j] > &scales[a] * d[a].abs() + &scales[b] * d[b].abs();
                }
                if !witnesses.iter().any(|x| *x) {
                    return Err("unproved global injectivity of the rounded section");
                }
            }
        }
        Ok(())
    }
}
