//! Equilibrium of the full system, including prescribed virtual motions.
//! Accumulate residuals in displacement differences only when the exact
//! trace map retained all three rigid translations. Check that the *raw*
//! assembled matrix still has these modes before using the identity.
use super::{Result, System};
use solidcraft_trivariate::tolerance::EQUILIBRIUM_RELATIVE;

#[inline]
pub(super) fn accumulate(sum: &mut f64, lost: &mut f64, value: f64) {
    let v = value - *lost;
    let next = *sum + v;
    *lost = (next - *sum) - v;
    *sum = next;
}

pub(super) struct Balance {
    pub reaction: [f64; 3],
    pub work: f64,
    pub residual: f64,
    pub imbalance: Option<f64>,
}

impl Balance {
    pub fn check(&self) -> Result<()> {
        if self
            .imbalance
            .is_some_and(|v| !v.is_finite() || v > EQUILIBRIUM_RELATIVE)
        {
            return Err("unbalanced support reactions".into());
        }
        if !(self.work.is_finite() && self.work > 0. && self.residual <= EQUILIBRIUM_RELATIVE) {
            return Err(format!("invalid work or residual {}", self.residual).into());
        }
        Ok(())
    }
}

impl System {
    /// Iterate over the same scalar triangle as the factorization. The
    /// diagonal 3 x 3 blocks also store a redundant upper triangle.
    fn apply_blocks(&self, mut add: impl FnMut(usize, usize, f64)) {
        for block in &self.entries {
            for a in 0..3 {
                for b in 0..3 {
                    let (i, j) = (block.row as usize + a, block.col as usize + b);
                    if i >= j {
                        let k = block.val[a][b];
                        add(i, j, k);
                        if i != j {
                            add(j, i, k);
                        }
                    }
                }
            }
        }
    }

    /// Check each row on each translation separately. A broken coupling
    /// must fail here, before a local reference could conceal its omission.
    pub(super) fn check_translations(&self) -> Result<()> {
        let mut totals = vec![[0.; 4]; self.rhs.len()];
        self.apply_blocks(|i, j, k| {
            totals[i][j % 3] += k;
            totals[i][3] += k.abs();
        });
        if totals.iter().any(|r| {
            !r[3].is_finite() || r[..3].iter().any(|v| v.abs() > EQUILIBRIUM_RELATIVE * r[3])
        }) {
            return Err("assembled stiffness lost a rigid translation".into());
        }
        Ok(())
    }

    pub(super) fn imbalance(&self, x: &[f64], relative: bool) -> Vec<f64> {
        let mut r = self.rhs.clone();
        if relative {
            // Sum_j K_ij = 0 for each component. Use the same reference
            // vector for every column in one row, including fixed entries.
            let mut lost = vec![0.; r.len()];
            self.apply_blocks(|i, j, k| {
                let delta = x[j] - x[i - i % 3 + j % 3];
                accumulate(&mut r[i], &mut lost[i], -k * delta);
            });
        } else {
            // The column formulation can contain an elastic foundation.
            self.apply_blocks(|i, j, k| r[i] -= k * x[j]);
        }
        r
    }

    pub(super) fn balance(&self, x: &[f64], r: &[f64]) -> Balance {
        let mut reaction = [0.; 3];
        let mut work = self.rhs.iter().zip(x).map(|(f, u)| f * u).sum::<f64>();
        let mut scale = 0.;
        for (&i, &value) in &self.fixed {
            work -= r[i] * value;
            scale += r[i] * r[i];
            reaction[i % 3] -= r[i];
        }
        let imbalance = (!self.fixed.is_empty()).then(|| {
            let gap = (0..3)
                .map(|d| (reaction[d] + self.applied[d]).powi(2))
                .sum::<f64>()
                .sqrt();
            gap / self.load.max(scale.sqrt())
        });
        let rhs2 = self.rhs.iter().map(|x| x * x).sum::<f64>();
        let free2 = r
            .iter()
            .enumerate()
            .filter(|(i, _)| !self.fixed.contains_key(i))
            .map(|(_, v)| v * v)
            .sum::<f64>();
        let residual = (free2 / rhs2.max(scale)).sqrt();
        Balance {
            reaction,
            work,
            residual,
            imbalance,
        }
    }
}

#[cfg(test)]
mod tests {
    use crate::solve::{System, Triplet, STEEL};
    #[test]
    fn a_missing_coupling_cannot_be_hidden_by_a_local_reference() {
        let mut sys = System::new(STEEL);
        sys.rhs.resize(6, 0.);
        let block = [[3., -2., 1.], [-2., 4., 0.], [1., 0., 5.]];
        sys.entries.push(Triplet::new(0, 0, block));
        sys.entries.push(Triplet::new(3, 3, block));
        assert!(sys.check_translations().is_err());
        sys.entries
            .push(Triplet::new(3, 0, block.map(|row| row.map(|x| -x))));
        sys.check_translations().unwrap();
        let x = [-7., 2., 4., -7., 2., 4.];
        assert_eq!(sys.imbalance(&x, true), [0.; 6]);
        // A missing cross term must fail even if all row totals
        // summed across the three directions happen to cancel.
        sys.entries[2].val[0][0] += 1.;
        sys.entries[2].val[0][1] -= 1.;
        sys.entries[2].val[1][0] -= 1.;
        sys.entries[2].val[1][1] += 1.;
        assert!(sys.check_translations().is_err());
    }
}
