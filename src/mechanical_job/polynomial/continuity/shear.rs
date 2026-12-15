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

// Pivot in exact arithmetic on the largest remaining coefficient. Keep
// fractions wide through back substitution and the residual check.
type Wide = BTreeMap<usize, Q>;
fn accumulate(row: &mut Wide, other: &Wide, factor: &Q) {
    for (&i, v) in other {
        let term = row.entry(i).or_default();
        *term += factor * v;
        if term.is_zero() {
            row.remove(&i);
        }
    }
}
pub(super) fn kernel(n: usize, eq: &[Row]) -> Result<(Vec<Row>, Vec<usize>)> {
    #[cfg(test)]
    if std::env::var_os("SCT_TRACE_OPERATOR").is_some()
        && std::env::var_os("SCT_TRACE_FLOAT").is_some()
    {
        return super::trace_float::trial(n, eq);
    }
    let mut pivot: Vec<Option<Wide>> = vec![None; n];
    let mut order: Vec<usize> = Vec::new();
    let mut rank = vec![usize::MAX; n];
    for equation in eq {
        let mut row = Wide::new();
        for (&j, &x) in equation {
            row.insert(j, rational(x));
        }
        // A pivot can introduce only later pivots. Visit just those
        // present in this sparse equation, in insertion order.
        while let Some(&j) = row
            .keys()
            .filter(|&&id| pivot[id].is_some())
            .min_by_key(|&&id| rank[id])
        {
            let v = row.remove(&j).unwrap();
            accumulate(&mut row, pivot[j].as_ref().unwrap(), &v);
        }
        if let Some((&j, _)) = row.iter().max_by_key(|(_, x)| x.abs()) {
            let d = -row.remove(&j).unwrap();
            for x in row.values_mut() {
                *x /= &d;
            }
            rank[j] = order.len();
            order.push(j);
            pivot[j] = Some(row);
        }
    }
    let free = (0..n).filter(|&j| pivot[j].is_none()).collect::<Vec<_>>();
    let mut map = vec![Wide::new(); n];
    for (i, &j) in free.iter().enumerate() {
        map[j].insert(i, Q::from_integer(1.into()));
    }
    for &j in order.iter().rev() {
        let mut row = Wide::new();
        for (&k, x) in pivot[j].as_ref().unwrap() {
            accumulate(&mut row, &map[k], x);
        }
        map[j] = row;
    }
    for equation in eq {
        let mut residual = Wide::new();
        for (&j, &x) in equation {
            accumulate(&mut residual, &map[j], &rational(x));
        }
        if !residual.is_empty() {
            return Err("nonzero wide jet residual");
        }
    }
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
