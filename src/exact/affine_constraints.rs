//! Sparse exact affine constraints with multiple right hand sides.
//! Unconstrained coordinates keep zero displacement.
use super::bezier::Q;
use num_traits::Zero;
use std::collections::BTreeMap;

pub(crate) type Row = BTreeMap<usize, Q>;
#[derive(Default)]
pub(crate) struct System<const M: usize> {
    pivots: BTreeMap<usize, (Row, [Q; M])>,
    order: Vec<usize>,
}
impl<const M: usize> System<M> {
    pub(crate) fn rank(&self) -> usize {
        self.order.len()
    }

    pub fn impose(&mut self, mut row: Row, mut rhs: [Q; M]) -> Result<(), &'static str> {
        row.retain(|_, x| !x.is_zero());
        for i in &self.order {
            if let Some(f) = row.remove(i) {
                let (terms, values) = &self.pivots[i];
                for (&j, c) in terms {
                    let t = row.entry(j).or_default();
                    *t -= &f * c;
                    if t.is_zero() {
                        row.remove(&j);
                    }
                }
                for (a, b) in rhs.iter_mut().zip(values) {
                    *a -= &f * b;
                }
            }
        }
        // Lexicographic elimination gives the same free coordinates under row permutation.
        let Some((&pivot, _)) = row.first_key_value() else {
            return if rhs.iter().all(Zero::is_zero) {
                Ok(())
            } else {
                Err("inconsistent affine constraints")
            };
        };
        let scale = row.remove(&pivot).ok_or("missing pivot")?;
        for x in row.values_mut().chain(rhs.iter_mut()) {
            *x /= &scale;
        }
        self.pivots.insert(pivot, (row, rhs));
        self.order.push(pivot);
        Ok(())
    }
    pub fn solve(&self, size: usize) -> Vec<[Q; M]> {
        let mut out = vec![std::array::from_fn(|_| Q::zero()); size];
        for i in self.order.iter().rev() {
            let (row, rhs) = &self.pivots[i];
            out[*i] = std::array::from_fn(|j| {
                row.iter()
                    .fold(rhs[j].clone(), |a, (&k, w)| a - w * &out[k][j])
            });
        }
        out
    }
}
