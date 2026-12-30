//! Exact inverse of the uniform Bernstein sampling matrix. Only the degree
//! determines this basis change. Never cache a user's geometry or samples.
use super::{sample_matrix, Q};
use crate::exact::{affine_constraints::System, spline::MAX_DEGREE};
use num_bigint::BigInt;
use num_integer::Integer;
use num_traits::{One, Zero};
use std::sync::OnceLock;

const WIDTH: usize = MAX_DEGREE + 1;

type Row = (BigInt, Vec<(usize, BigInt)>);
pub(super) struct Extraction(Vec<Row>);

fn integers<'a>(values: impl Iterator<Item = &'a Q> + Clone) -> (BigInt, Vec<BigInt>) {
    let den = values.clone().fold(BigInt::one(), |d, q| d.lcm(q.denom()));
    let scaled = values.map(|q| q.numer() * (&den / q.denom())).collect();
    (den, scaled)
}

impl Extraction {
    pub(super) fn at(degree: usize) -> Result<&'static Self, &'static str> {
        static TABLE: [OnceLock<Result<Extraction, &'static str>>; WIDTH] =
            [const { OnceLock::new() }; WIDTH];
        if !(1..WIDTH).contains(&degree) {
            return Err("invalid interpolation degree");
        }
        TABLE[degree]
            .get_or_init(|| Self::build(degree))
            .as_ref()
            .map_err(|e| *e)
    }

    fn build(degree: usize) -> Result<Self, &'static str> {
        let n = degree + 1;
        let mut system = System::<WIDTH>::default();
        for (i, row) in sample_matrix(degree).into_iter().enumerate() {
            system.impose(
                row,
                std::array::from_fn(|j| if i == j { Q::one() } else { Q::zero() }),
            )?;
        }
        if system.rank() != n {
            return Err("singular Bernstein sampling matrix");
        }
        let rows = system
            .solve(n)
            .into_iter()
            .map(|row| {
                let (den, terms) = integers(row[..n].iter());
                (
                    den,
                    terms
                        .into_iter()
                        .enumerate()
                        .filter(|(_, c)| !c.is_zero())
                        .collect(),
                )
            })
            .collect();
        Ok(Self(rows))
    }

    pub(super) fn apply<const N: usize>(&self, samples: &[[Q; N]]) -> Vec<[Q; N]> {
        // Clear denominators before the dot products. The endpoints interpolate.
        debug_assert_eq!(samples.len(), self.0.len());
        let mut out = samples.to_vec();
        let last = samples.len() - 1;
        for i in 0..N {
            let (scale, input) = integers(samples.iter().map(|h| &h[i]));
            for ((den, terms), pole) in self.0[1..last].iter().zip(&mut out[1..last]) {
                let sum = terms.iter().map(|(k, a)| &input[*k] * a).sum();
                pole[i] = Q::new(sum, den * &scale);
            }
        }
        out
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::exact::{bezier::evaluate, spline_tensor::interpolate_line};

    #[test]
    fn exact_reconstruction_of_mixed_denominator_lines() {
        let mut seed = 0x92ad_b733_u32;
        let mut next = || {
            seed = seed.wrapping_mul(1664525).wrapping_add(1013904223);
            seed
        };
        for index in 0..50 {
            let degree = 1 + index % MAX_DEGREE;
            let controls = (0..=degree)
                .map(|_| {
                    std::array::from_fn::<_, 4, _>(|_| {
                        Q::new((next() as i32).into(), (1 + next() % 257).into())
                    })
                })
                .collect::<Vec<_>>();
            let samples = (0..=degree)
                .map(|i| evaluate(&controls, &Q::new(i.into(), degree.into())))
                .collect::<Vec<_>>();
            assert_eq!(interpolate_line(&samples).unwrap(), controls);
        }
        assert!(interpolate_line::<1>(&[]).is_err());
        assert!(interpolate_line(&vec![[Q::one()]; MAX_DEGREE + 2]).is_err());
    }
}
