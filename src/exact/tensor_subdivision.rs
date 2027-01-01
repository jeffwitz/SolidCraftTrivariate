//! Exact midpoint restriction of a scalar tensor Bernstein polynomial.
use super::polynomial::split_bernstein_half;
use num_rational::BigRational;

pub(crate) fn split_axis_half(
    degrees: [usize; 3],
    coefficients: &[BigRational],
    axis: usize,
) -> Result<(Vec<BigRational>, Vec<BigRational>), &'static str> {
    split(degrees, coefficients, axis, split_bernstein_half)
}

pub(super) fn split<T: Clone>(
    degrees: [usize; 3],
    coefficients: &[T],
    axis: usize,
    half: impl Fn(&[T]) -> Result<(Vec<T>, Vec<T>), &'static str>,
) -> Result<(Vec<T>, Vec<T>), &'static str> {
    if axis >= 3 {
        return Err("invalid Bernstein split axis");
    }
    let shape = degrees.map(|n| n.checked_add(1));
    let [Some(a), Some(b), Some(c)] = shape else {
        return Err("Bernstein shape overflow");
    };
    let shape = [a, b, c];
    if a.checked_mul(b).and_then(|n| n.checked_mul(c)) != Some(coefficients.len()) {
        return Err("invalid Bernstein coefficient count");
    }
    let stride: usize = shape[axis + 1..].iter().product();
    let width = shape[axis] * stride;
    let mut left = coefficients.to_vec();
    let mut right = left.clone();
    for start in (0..coefficients.len()).step_by(width) {
        for offset in 0..stride {
            let at = |i: usize| start + offset + i * stride;
            let row = (0..shape[axis])
                .map(|i| coefficients[at(i)].clone())
                .collect::<Vec<_>>();
            let (l, r) = half(&row)?;
            for (i, (lo, hi)) in l.into_iter().zip(r).enumerate() {
                left[at(i)] = lo;
                right[at(i)] = hi;
            }
        }
    }
    Ok((left, right))
}

use num_bigint::BigInt;
use num_integer::Integer;
use num_traits::One;

/// Both halves of one Bernstein row, times two to the degree: the integer
/// triangle needs no division.
fn integer_halves<T: Clone>(
    row: &[T],
    add: impl Fn(&T, &T) -> T,
    shift: impl Fn(&T, usize) -> T,
) -> (Vec<T>, Vec<T>) {
    let n = row.len() - 1;
    let mut work = row.to_vec();
    let mut left = Vec::with_capacity(n + 1);
    let mut right = Vec::with_capacity(n + 1);
    for k in (0..=n).rev() {
        left.push(shift(&work[0], k));
        right.push(shift(&work[k], k));
        for j in 0..k {
            work[j] = add(&work[j], &work[j + 1]);
        }
    }
    right.reverse();
    (left, right)
}

/// Halves of an integer homogeneous net. They gain one common positive
/// factor, which a homogeneous point ignores.
pub(crate) fn halve_controls<const N: usize>(
    degrees: [usize; 3],
    controls: &[[BigInt; N]],
    axis: usize,
) -> Result<[Vec<[BigInt; N]>; 2], &'static str> {
    let (l, r) = split(degrees, controls, axis, |row| {
        Ok(integer_halves(
            row,
            |a, b| std::array::from_fn(|i| &a[i] + &b[i]),
            |a, k| std::array::from_fn(|i| &a[i] << k),
        ))
    })?;
    Ok([l, r])
}

/// Exact dyadic subdivisions with one denominator per net. This avoids
/// reducing every intermediate value of every de Casteljau triangle.
pub(crate) struct IntegerNet {
    degrees: [usize; 3],
    pub coeff: Vec<BigInt>,
    pub scale: BigInt,
}
impl IntegerNet {
    /// Coefficients carrying their tensor binomial factors. Clear those
    /// factors once and keep the exact common scale through subdivision.
    pub(super) fn from_binomial(
        degrees: [usize; 3],
        mut coeff: Vec<BigInt>,
    ) -> Result<Self, &'static str> {
        let count = degrees.into_iter().try_fold(1usize, |size, degree| {
            size.checked_mul(degree.checked_add(1)?)
        });
        if count != Some(coeff.len()) {
            return Err("invalid scaled Bernstein net");
        }
        let scale = super::tensor_jacobian::unscale_bernstein(degrees, &mut coeff);
        Ok(Self {
            degrees,
            coeff,
            scale,
        })
    }
    pub fn from((degrees, c): ([usize; 3], Vec<BigRational>)) -> Self {
        let scale = c.iter().fold(BigInt::one(), |a, b| a.lcm(b.denom()));
        let coeff = c.iter().map(|x| x.numer() * (&scale / x.denom())).collect();
        Self {
            degrees,
            coeff,
            scale,
        }
    }
    /// All Bernstein control rows in this direction are constant iff the
    /// polynomial is independent of it. One denominator covers the net.
    pub(crate) fn varies(&self, axis: usize) -> bool {
        let stride = self.degrees[axis + 1..]
            .iter()
            .map(|n| n + 1)
            .product::<usize>();
        let width = (self.degrees[axis] + 1) * stride;
        self.coeff
            .chunks_exact(width)
            .any(|line| line[stride..] != line[..width - stride])
    }

    pub fn half(&self, axis: usize) -> Result<(Self, Self), &'static str> {
        let (l, r) = split(self.degrees, &self.coeff, axis, |row| {
            Ok(integer_halves(row, |a, b| a + b, |a, k| a << k))
        })?;
        let wrap = |coeff| Self {
            degrees: self.degrees,
            coeff,
            scale: &self.scale << self.degrees[axis],
        };
        Ok((wrap(l), wrap(r)))
    }
}

#[cfg(test)]
mod integer_checks {
    use super::*;
    #[test]
    fn variation_respects_tensor_stride() {
        for axis in 0..3 {
            let stride = [12, 4, 1][axis];
            let c = (0..24)
                .map(|i| BigRational::from_integer(((i / stride) % (axis + 2)).into()))
                .collect();
            let net = IntegerNet::from(([1, 2, 3], c));
            for i in 0..3 {
                assert_eq!(net.varies(i), i == axis);
            }
        }
    }
    #[test]
    fn dyadic_matches_rational_on_each_axis() {
        let d = [1, 3, 2];
        let v: Vec<_> = (0..24)
            .map(|i| BigRational::new((i - 12).into(), (i + 1).into()))
            .collect();
        let original = IntegerNet::from((d, v.clone()));
        for axis in 0..3 {
            let (a, b) = original.half(axis).unwrap();
            let values = |x: IntegerNet| {
                x.coeff
                    .into_iter()
                    .map(|c| BigRational::new(c, x.scale.clone()))
                    .collect::<Vec<_>>()
            };
            assert_eq!(
                (values(a), values(b)),
                split_axis_half(d, &v, axis).unwrap()
            );
        }
    }
}
