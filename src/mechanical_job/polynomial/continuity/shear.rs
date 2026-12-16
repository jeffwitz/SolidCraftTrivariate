//! D_b + r D_a + sum_j beta_j(t_j) T_j = 0, in common face coordinates.
//! Each affine beta preserves the full tensor Q2 trace derivative space.
use super::*;
use num_bigint::BigInt;

pub(super) struct Transition {
    pub r: Ratio,
    pub beta: [[Ratio; 2]; 2],
}

impl Jet {
    pub(super) fn transition(&self, b: &Self) -> Option<Transition> {
        if let Some(r) = self.scale(b) {
            return Some(Transition {
                r,
                beta: [[Ratio::zero(); 2]; 2],
            });
        }
        if self.shape != b.shape
            || self.trace != b.trace
            || self.trace.chunks_exact(4).any(|p| p[3] != self.trace[3])
        {
            return None;
        }
        // Bernstein coefficients of (1-t)T and tT are forward/backward
        // differences multiplied by d-i and i. Require the whole identity.
        let mut pivots: [Option<[Q; 6]>; 5] = Default::default();
        for k in 0..self.trace.len() {
            let mut row: [Q; 6] = Default::default();
            row[0] = self.inward[k].clone();
            row[5] = -&b.inward[k];
            for (j, stride) in [4 * self.shape[1], 4].into_iter().enumerate() {
                let i = k / stride % self.shape[j];
                let left = self.shape[j] - 1 - i;
                if left > 0 {
                    row[1 + 2 * j] =
                        (&self.trace[k + stride] - &self.trace[k]) * BigInt::from(left);
                }
                if i > 0 {
                    row[2 + 2 * j] = (&self.trace[k] - &self.trace[k - stride]) * BigInt::from(i);
                }
            }
            for i in 0..5 {
                if row[i].is_zero() {
                    continue;
                }
                let scale = row[i].clone();
                if let Some(p) = &pivots[i] {
                    for j in i..6 {
                        row[j] -= &scale * &p[j];
                    }
                } else {
                    for v in &mut row[i..] {
                        *v /= &scale;
                    }
                    pivots[i] = Some(row.clone());
                    row[5] = Q::zero();
                    break;
                }
            }
            if !row[5].is_zero() {
                return None;
            }
        }
        let mut x: [Q; 5] = Default::default();
        for i in (0..5).rev() {
            let p = pivots[i].as_ref()?;
            x[i] = &p[5] - (i + 1..5).map(|j| &p[j] * &x[j]).sum::<Q>();
        }
        if !x[0].is_positive() {
            return None;
        }
        let [r, a, b, c, d] = x.map(|v| stored(&v).ok());
        Some(Transition {
            r: r?,
            beta: [[a?, b?], [c?, d?]],
        })
    }
}

impl Transition {
    pub fn sheared(&self) -> bool {
        self.beta.iter().flatten().any(|&v| v != Ratio::zero())
    }
    pub fn extend(&self, row: &mut Row, face: Face, c: &Cell, k: usize) -> Result<()> {
        for (j, stride) in [3, 1].into_iter().enumerate() {
            let i = k / stride % 3;
            for (n, end) in [(2 - i, 0), (i, 1)] {
                let v = self.beta[j][end];
                if n == 0 || v == Ratio::zero() {
                    continue;
                }
                let first = if end == 0 { k } else { k - stride };
                let coeff = v.checked_mul(Ratio::new(n as i128, 2)?)?;
                add(
                    row,
                    face.line(c, first)[0],
                    Ratio::zero().checked_sub(coeff)?,
                )?;
                add(row, face.line(c, first + stride)[0], coeff)?;
            }
        }
        Ok(())
    }
}

pub(super) fn kernel(n: usize, eq: &[Row]) -> Result<(Vec<Row>, Vec<usize>)> {
    #[cfg(test)]
    if std::env::var_os("SCT_TRACE_OPERATOR").is_some()
        && std::env::var_os("SCT_TRACE_FLOAT").is_some()
    {
        return super::trace_float::trial(n, eq);
    }
    let rows = eq
        .iter()
        .map(|r| r.iter().map(|(&i, &x)| (i, rational(x))).collect())
        .collect::<Vec<_>>();
    let (map, free) = crate::spline_constraints::wide_kernel(n, &rows)?;
    let packed = map
        .iter()
        .map(|r| {
            r.iter()
                .map(|(&j, x)| Ok((j, packed_ratio(x)?)))
                .collect::<Result<Row>>()
        })
        .collect::<Result<Vec<_>>>()?;
    let packed = packed
        .into_iter()
        .map(|mut row| {
            row.retain(|_, r| *r != Ratio::zero());
            row
        })
        .collect();
    Ok((packed, free))
}
