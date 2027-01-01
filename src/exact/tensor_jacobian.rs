//! Exact tensor Bernstein Jacobian helpers used by singular-map certificates.

pub(crate) mod composition;
pub(crate) mod planar;
pub(crate) mod planar_orientation;
pub(crate) mod rounded_boundary;
use super::polynomial::{binomial, divide_tensor_bernstein_boundary};
use num_bigint::BigInt;
use num_integer::Integer;
use num_rational::BigRational;
use num_traits::{One, Zero};

#[derive(Clone)]
pub(crate) struct TensorBernstein {
    degrees: [usize; 3],
    pub(crate) values: Vec<BigRational>,
}

impl TensorBernstein {
    pub(crate) fn new(degrees: [usize; 3], values: Vec<BigRational>) -> Result<Self, &'static str> {
        let count = coefficient_count(degrees)?;
        if values.len() != count {
            return Err("invalid exact tensor Bernstein coefficient count");
        }
        Ok(Self { degrees, values })
    }

    #[cfg(test)]
    fn zeros(degrees: [usize; 3]) -> Result<Self, &'static str> {
        Self::new(
            degrees,
            vec![BigRational::zero(); coefficient_count(degrees)?],
        )
    }

    pub(crate) fn derivative(&self, axis: usize) -> Result<Self, &'static str> {
        if axis >= 3 || self.degrees[axis] == 0 {
            return Err("exact tensor Bernstein derivative requires positive degree");
        }
        let mut degrees = self.degrees;
        degrees[axis] -= 1;
        let mut values = vec![BigRational::zero(); coefficient_count(degrees)?];
        let factor = BigRational::from_integer(BigInt::from(self.degrees[axis]));
        for_each_index(degrees, |target| {
            let mut next = target;
            next[axis] += 1;
            values[flat(target, degrees)] = (&self.values[flat(next, self.degrees)]
                - &self.values[flat(target, self.degrees)])
                * &factor;
        });
        Self::new(degrees, values)
    }

    pub(crate) fn product(&self, other: &Self) -> Result<Self, &'static str> {
        let degrees: [Option<usize>; 3] =
            std::array::from_fn(|axis| self.degrees[axis].checked_add(other.degrees[axis]));
        let degrees = [
            degrees[0].ok_or("exact Jacobian degree overflow")?,
            degrees[1].ok_or("exact Jacobian degree overflow")?,
            degrees[2].ok_or("exact Jacobian degree overflow")?,
        ];
        let count = coefficient_count(degrees)?;
        let (left, left_denominator) = self.integer_product_terms();
        let (right, right_denominator) = other.integer_product_terms();
        let mut convolution = vec![BigInt::zero(); count];
        accumulate_product(&mut convolution, degrees, &left, &right, true);
        let denominator = left_denominator * right_denominator;
        let mut values = Vec::with_capacity(count);
        for_each_index(degrees, |i| {
            let value = std::mem::take(&mut convolution[flat(i, degrees)]);
            values.push(BigRational::new(
                value,
                &denominator * tensor_binomial(degrees, i),
            ));
        });
        Self::new(degrees, values)
    }

    // Multiplication in B^n_i = binom(n,i) t^i (1-t)^(n-i) becomes
    // integer convolution after premultiplying each input coefficient by
    // its binomial and clearing one denominator per operand.
    fn integer_product_terms(&self) -> (Vec<([usize; 3], BigInt)>, BigInt) {
        let denominator = self
            .values
            .iter()
            .fold(BigInt::one(), |lcm, x| lcm.lcm(x.denom()));
        let mut terms = Vec::new();
        for_each_index(self.degrees, |i| {
            let x = &self.values[flat(i, self.degrees)];
            if !x.is_zero() {
                terms.push((
                    i,
                    x.numer() * (&denominator / x.denom()) * tensor_binomial(self.degrees, i),
                ));
            }
        });
        (terms, denominator)
    }

    pub(crate) fn add_signed(&mut self, other: &Self, sign: i8) -> Result<(), &'static str> {
        if self.degrees != other.degrees {
            return Err("exact Jacobian determinant terms have inconsistent degrees");
        }
        for (left, right) in self.values.iter_mut().zip(&other.values) {
            if sign > 0 {
                *left += right;
            } else {
                *left -= right;
            }
        }
        Ok(())
    }
}

/// Prove whether the exact twice-divided homogeneous Jacobian numerator has
/// an identically zero coefficient plane on any parameter boundary.
///
/// This is a conservative classification predicate: `true` means strict
/// positivity on the closed quotient domain cannot hold. It deliberately
/// performs no subdivision or floating-point evaluation.
pub(crate) fn point_collapsed_quotient_has_zero_boundary_plane(
    degrees: [usize; 3],
    controls: &[[i64; 4]],
    face_axis: usize,
    upper: bool,
) -> Result<bool, &'static str> {
    if face_axis >= 3 || degrees.iter().any(|degree| *degree == 0) {
        return Err("invalid exact point-face Jacobian input");
    }
    if controls.len() != coefficient_count(degrees)? {
        return Err("invalid exact point-face control count");
    }
    let numerator = exact_homogeneous_jacobian_numerator(degrees, controls)?;
    let (quotient_degrees, quotient) =
        divide_tensor_bernstein_boundary(numerator.degrees, &numerator.values, face_axis, upper)?;
    let (quotient_degrees, quotient) =
        divide_tensor_bernstein_boundary(quotient_degrees, &quotient, face_axis, upper)?;
    Ok((0..3).any(|axis| {
        [false, true]
            .into_iter()
            .any(|upper| boundary_plane_is_zero(&quotient, quotient_degrees, axis, upper))
    }))
}

/// Exact Bernstein coefficients of det(H_u, H_v, H_w, H).
/// Construction-specific certificates may inspect this numerator without
/// duplicating homogeneous differentiation or determinant arithmetic.
pub(crate) fn homogeneous_jacobian_coefficients(
    degrees: [usize; 3],
    controls: &[[i64; 4]],
) -> Result<([usize; 3], Vec<BigRational>), &'static str> {
    let numerator = exact_homogeneous_jacobian_numerator(degrees, controls)?;
    Ok((numerator.degrees, numerator.values))
}

/// Exact Bernstein coefficients of the numerator `P_axis W - P W_axis`
/// for one rational coordinate `P/W`.
pub(crate) fn homogeneous_coordinate_derivative_numerator<C: super::vector::Coefficient + Copy>(
    degrees: [usize; 3],
    controls: &[[C; 4]],
    component: usize,
    axis: usize,
) -> Result<([usize; 3], Vec<BigRational>), &'static str> {
    if component >= 3 || axis >= 3 || controls.iter().any(|point| point[3] <= C::zero()) {
        return Err("invalid homogeneous coordinate derivative input");
    }
    if controls.len() != coefficient_count(degrees)? {
        return Err("invalid homogeneous coordinate control count");
    }
    if degrees[axis] == 0 {
        return Ok((degrees, vec![BigRational::zero(); controls.len()]));
    }
    let coordinate = TensorBernstein::new(
        degrees,
        controls
            .iter()
            .map(|point| BigRational::from_integer(point[component].into()))
            .collect(),
    )?;
    let weight = TensorBernstein::new(
        degrees,
        controls
            .iter()
            .map(|point| BigRational::from_integer(point[3].into()))
            .collect(),
    )?;
    let mut numerator = coordinate.derivative(axis)?.product(&weight)?;
    numerator.add_signed(&coordinate.product(&weight.derivative(axis)?)?, -1)?;
    Ok((numerator.degrees, numerator.values))
}

fn exact_homogeneous_jacobian_numerator(
    degrees: [usize; 3],
    controls: &[[i64; 4]],
) -> Result<TensorBernstein, &'static str> {
    let (total_degrees, mut sum) = scaled_jacobian(degrees, controls)?;
    let mut values = Vec::with_capacity(sum.len());
    for_each_index(total_degrees, |i| {
        let value = std::mem::take(&mut sum[flat(i, total_degrees)]);
        values.push(BigRational::new(value, tensor_binomial(total_degrees, i)));
    });
    TensorBernstein::new(total_degrees, values)
}

/// det(H_u, H_v, H_w, H) in the scaled Bernstein basis. Each
/// coefficient includes its positive tensor binomial. This is enough for
/// sign and zero-set checks. Remove the scaling before subdivision.
pub(crate) fn scaled_jacobian<C: Copy + Into<i128>>(
    degrees: [usize; 3],
    controls: &[[C; 4]],
) -> Result<([usize; 3], Vec<BigInt>), &'static str> {
    if degrees.contains(&0) || coefficient_count(degrees)? != controls.len() {
        return Err("invalid exact Jacobian control net");
    }
    // Compute the determinant in powers. Differentiation removes constant
    // directions and elevated degrees cancel before the sparse products.
    let scaled = integer_jet(degrees, controls, |c| BigInt::from(c.into()));
    // All terms share these degrees, regardless of which rows supply the derivatives.
    let minor_degrees = |first: usize, second: usize| -> Result<[usize; 3], &'static str> {
        let mut result = [0; 3];
        for (axis, d) in result.iter_mut().enumerate() {
            *d = matrix_degree(degrees, first, axis)
                .checked_add(matrix_degree(degrees, second, axis))
                .ok_or("exact Jacobian degree overflow")?;
        }
        Ok(result)
    };
    let left_degrees = minor_degrees(0, 1)?;
    let right_degrees = minor_degrees(2, 3)?;
    let mut total_degrees = [0; 3];
    for (axis, d) in total_degrees.iter_mut().enumerate() {
        *d = left_degrees[axis]
            .checked_add(right_degrees[axis])
            .ok_or("exact Jacobian degree overflow")?;
    }
    let mut sum = vec![BigInt::zero(); coefficient_count(total_degrees)?];
    // Laplace expansion in the first two columns of (H_u, H_v, H_w, H).
    for (i, j, k, l, positive) in [
        (0, 1, 2, 3, true),
        (0, 2, 1, 3, false),
        (0, 3, 1, 2, true),
        (1, 2, 0, 3, true),
        (1, 3, 0, 2, false),
        (2, 3, 0, 1, true),
    ] {
        let left = integer_minor(&scaled, i, j, [0, 1], left_degrees)?;
        let right = integer_minor(&scaled, k, l, [2, 3], right_degrees)?;
        accumulate_product(&mut sum, total_degrees, &left, &right, positive);
    }
    change_basis(&mut sum, total_degrees, true);
    Ok((total_degrees, sum))
}

/// Sparse monomial coefficients of the homogeneous components and their
/// three first derivatives. The caller has already checked the net shape.
fn integer_jet<C: Clone>(
    degrees: [usize; 3],
    controls: &[[C; 4]],
    to_integer: impl Fn(C) -> BigInt,
) -> [[IntegerTerms; 4]; 4] {
    let weights = binomial_rows(degrees);
    std::array::from_fn(|component| {
        let mut values = Vec::with_capacity(controls.len());
        for_each_index(degrees, |[i, j, k]| {
            let v = to_integer(controls[values.len()][component].clone());
            values.push(&weights[0][i] * &weights[1][j] * &weights[2][k] * v);
        });
        change_basis(&mut values, degrees, false);
        let mut row: [IntegerTerms; 4] = std::array::from_fn(|_| Vec::new());
        for_each_index(degrees, |i| {
            let value = std::mem::take(&mut values[flat(i, degrees)]);
            if !value.is_zero() {
                for axis in 0..3 {
                    if i[axis] > 0 {
                        let mut j = i;
                        j[axis] -= 1;
                        row[axis].push((j, &value * i[axis]));
                    }
                }
                row[3].push((i, value));
            }
        });
        row
    })
}

fn binomial_rows(d: [usize; 3]) -> [Vec<BigInt>; 3] {
    d.map(|n| (0..=n).map(|k| binomial(n, k)).collect())
}

/// Product of two Bernstein tensors of the same degrees. Each coefficient
/// keeps its positive tensor binomial, which does not change its sign.
pub(crate) fn weighted_product(
    degrees: [usize; 3],
    left: &[BigInt],
    right: &[BigInt],
) -> Result<Vec<BigInt>, &'static str> {
    let count = coefficient_count(degrees)?;
    if left.len() != count || right.len() != count {
        return Err("invalid Bernstein product");
    }
    let weights = binomial_rows(degrees);
    let terms = |values: &[BigInt]| {
        let mut terms = IntegerTerms::new();
        for_each_index(degrees, |[i, j, k]| {
            let weight = &weights[0][i] * &weights[1][j] * &weights[2][k];
            terms.push(([i, j, k], weight * &values[terms.len()]));
        });
        terms
    };
    let out = degrees.map(|n| 2 * n);
    let mut product = vec![BigInt::zero(); coefficient_count(out)?];
    accumulate_product(&mut product, out, &terms(left), &terms(right), true);
    Ok(product)
}

/// Check X² + Y² + Z² = W² identically on a homogeneous tensor net.
/// Apply the same binomial scaling and exact power products as for
/// the determinant. All components must use a common homogeneous scale.
pub(crate) fn unit_sphere_identity(
    degrees: [usize; 3],
    net: &[[BigInt; 4]],
) -> Result<bool, &'static str> {
    if coefficient_count(degrees)? != net.len() {
        return Err("invalid unit-sphere net");
    }
    let out = degrees.map(|n| n.saturating_mul(2));
    let mut defect = vec![BigInt::zero(); coefficient_count(out)?];
    let weights = binomial_rows(degrees);
    for a in 0..4 {
        let mut values = Vec::with_capacity(net.len());
        for_each_index(degrees, |[i, j, k]| {
            values.push(&weights[0][i] * &weights[1][j] * &weights[2][k] * &net[values.len()][a]);
        });
        change_basis(&mut values, degrees, false);
        let mut terms = IntegerTerms::new();
        for_each_index(degrees, |index| {
            let v = std::mem::take(&mut values[flat(index, degrees)]);
            if !v.is_zero() {
                terms.push((index, v));
            }
        });
        accumulate_product(&mut defect, out, &terms, &terms, a < 3);
    }
    Ok(defect.iter().all(Zero::is_zero))
}

/// Axis by axis, expand t^i (1-t)^(n-i) in powers. The triangular
/// transform has entries (-1)^(j-i) C(n-i,j-i) for j >= i. Its inverse
/// uses the same Pascal additions with all signs positive. Keep the full
/// nominal degree even when the polynomial has lower actual degree.
fn change_basis(values: &mut [BigInt], d: [usize; 3], inverse: bool) {
    let mut stride = 1;
    for &degree in d.iter().rev() {
        let block = (degree + 1) * stride;
        for chunk in values.chunks_exact_mut(block) {
            for end in (1..=degree).rev() {
                for j in stride..(end + 1) * stride {
                    let (left, right) = chunk.split_at_mut(j);
                    let previous = &left[j - stride];
                    if !previous.is_zero() {
                        if inverse {
                            right[0] += previous;
                        } else {
                            right[0] -= previous;
                        }
                    }
                }
            }
        }
        stride = block;
    }
}

/// Clear binomial factors with a single positive common scale, preserving
/// signs and the exact polynomial for subdivision and witness evaluation.
pub(crate) fn unscale_bernstein(d: [usize; 3], values: &mut [BigInt]) -> BigInt {
    let multipliers = binomial_rows(d).map(|row| {
        let lcm = row.iter().fold(BigInt::one(), |s, w| s.lcm(w));
        row.into_iter().map(|w| &lcm / w).collect::<Vec<_>>()
    });
    for_each_index(d, |[i, j, k]| {
        values[flat([i, j, k], d)] *= &multipliers[0][i] * &multipliers[1][j] * &multipliers[2][k];
    });
    // The binomial at index zero is one in every direction.
    &multipliers[0][0] * &multipliers[1][0] * &multipliers[2][0]
}

fn matrix_degree(degrees: [usize; 3], column: usize, axis: usize) -> usize {
    degrees[axis] - usize::from(column == axis)
}

type IntegerTerms = Vec<([usize; 3], BigInt)>;

fn accumulate_product(
    output: &mut [BigInt],
    degrees: [usize; 3],
    left: &IntegerTerms,
    right: &IntegerTerms,
    positive: bool,
) {
    for (i, a) in left {
        for (j, b) in right {
            let target = std::array::from_fn(|axis| i[axis] + j[axis]);
            let entry = &mut output[flat(target, degrees)];
            if positive {
                *entry += a * b;
            } else {
                *entry -= a * b;
            }
        }
    }
}

fn integer_minor(
    matrix: &[[IntegerTerms; 4]; 4],
    i: usize,
    j: usize,
    [first, second]: [usize; 2],
    degrees: [usize; 3],
) -> Result<IntegerTerms, &'static str> {
    let mut dense = vec![BigInt::zero(); coefficient_count(degrees)?];
    accumulate_product(
        &mut dense,
        degrees,
        &matrix[i][first],
        &matrix[j][second],
        true,
    );
    accumulate_product(
        &mut dense,
        degrees,
        &matrix[j][first],
        &matrix[i][second],
        false,
    );
    Ok(sparse(degrees, dense))
}

fn sparse(degrees: [usize; 3], mut dense: Vec<BigInt>) -> IntegerTerms {
    let mut terms = Vec::new();
    for_each_index(degrees, |index| {
        let coefficient = std::mem::take(&mut dense[flat(index, degrees)]);
        if !coefficient.is_zero() {
            terms.push((index, coefficient));
        }
    });
    terms
}

#[cfg(test)]
fn jacobian_matrix(
    degrees: [usize; 3],
    controls: &[[i64; 4]],
) -> Result<[[TensorBernstein; 4]; 4], &'static str> {
    let component = |component: usize| {
        TensorBernstein::new(
            degrees,
            controls
                .iter()
                .map(|point| BigRational::from_integer(BigInt::from(point[component])))
                .collect(),
        )
    };
    let components = [component(0)?, component(1)?, component(2)?, component(3)?];
    let derivatives = [
        [
            components[0].derivative(0)?,
            components[0].derivative(1)?,
            components[0].derivative(2)?,
        ],
        [
            components[1].derivative(0)?,
            components[1].derivative(1)?,
            components[1].derivative(2)?,
        ],
        [
            components[2].derivative(0)?,
            components[2].derivative(1)?,
            components[2].derivative(2)?,
        ],
        [
            components[3].derivative(0)?,
            components[3].derivative(1)?,
            components[3].derivative(2)?,
        ],
    ];
    let matrix: [[TensorBernstein; 4]; 4] = std::array::from_fn(|row| {
        [
            derivatives[row][0].clone(),
            derivatives[row][1].clone(),
            derivatives[row][2].clone(),
            components[row].clone(),
        ]
    });

    Ok(matrix)
}

#[cfg(test)]
fn permutation_determinant(
    matrix: &[[TensorBernstein; 4]; 4],
) -> Result<TensorBernstein, &'static str> {
    let mut determinant: Option<TensorBernstein> = None;
    for permutation in permutations_4() {
        let mut term = matrix[0][permutation[0]].clone();
        for row in 1..4 {
            term = term.product(&matrix[row][permutation[row]])?;
        }
        let sign = permutation_sign(&permutation);
        if let Some(sum) = &mut determinant {
            sum.add_signed(&term, sign)?;
        } else if sign > 0 {
            determinant = Some(term);
        } else {
            let mut negative = TensorBernstein::zeros(term.degrees)?;
            negative.add_signed(&term, -1)?;
            determinant = Some(negative);
        }
    }
    determinant.ok_or("empty exact homogeneous Jacobian determinant")
}

fn tensor_binomial(degrees: [usize; 3], indices: [usize; 3]) -> BigInt {
    (0..3).map(|a| binomial(degrees[a], indices[a])).product()
}

fn coefficient_count(degrees: [usize; 3]) -> Result<usize, &'static str> {
    degrees.iter().try_fold(1usize, |count, degree| {
        count
            .checked_mul(
                degree
                    .checked_add(1)
                    .ok_or("exact tensor Bernstein size overflow")?,
            )
            .ok_or("exact tensor Bernstein size overflow")
    })
}

fn flat(index: [usize; 3], degrees: [usize; 3]) -> usize {
    (index[0] * (degrees[1] + 1) + index[1]) * (degrees[2] + 1) + index[2]
}

fn for_each_index(degrees: [usize; 3], mut visit: impl FnMut([usize; 3])) {
    for i in 0..=degrees[0] {
        for j in 0..=degrees[1] {
            for k in 0..=degrees[2] {
                visit([i, j, k]);
            }
        }
    }
}

#[cfg(test)]
fn permutations_4() -> [[usize; 4]; 24] {
    let mut output = [[0; 4]; 24];
    let mut count = 0;
    fn visit(
        output: &mut [[usize; 4]; 24],
        count: &mut usize,
        current: &mut [usize; 4],
        used: &mut [bool; 4],
        depth: usize,
    ) {
        if depth == 4 {
            output[*count] = *current;
            *count += 1;
            return;
        }
        for value in 0..4 {
            if !used[value] {
                used[value] = true;
                current[depth] = value;
                visit(output, count, current, used, depth + 1);
                used[value] = false;
            }
        }
    }
    visit(&mut output, &mut count, &mut [0; 4], &mut [false; 4], 0);
    output
}

#[cfg(test)]
fn permutation_sign(permutation: &[usize; 4]) -> i8 {
    let inversions = (0..4)
        .flat_map(|i| (i + 1..4).map(move |j| (i, j)))
        .filter(|(i, j)| permutation[*i] > permutation[*j])
        .count();
    if inversions % 2 == 0 {
        1
    } else {
        -1
    }
}

fn boundary_plane_is_zero(
    coefficients: &[BigRational],
    degrees: [usize; 3],
    axis: usize,
    upper: bool,
) -> bool {
    let boundary = if upper { degrees[axis] } else { 0 };
    let mut zero = true;
    for_each_index(degrees, |index| {
        if index[axis] == boundary && !coefficients[flat(index, degrees)].is_zero() {
            zero = false;
        }
    });
    zero
}

#[cfg(test)]
mod tests {
    use super::point_collapsed_quotient_has_zero_boundary_plane;

    #[test]
    fn integer_minors_match_every_rational_determinant_coefficient() {
        use super::*;
        for degrees in [[1, 2, 1], [2, 1, 2], [1, 1, 3]] {
            let mut controls = Vec::new();
            for_each_index(degrees, |indices| {
                let [i, j, k] = indices.map(|n| n as i64);
                controls.push([2 * i - j * k, j * j + i * k, k + i * j, 1 + i + j * j + k]);
            });
            let expected =
                permutation_determinant(&jacobian_matrix(degrees, &controls).unwrap()).unwrap();
            let actual = exact_homogeneous_jacobian_numerator(degrees, &controls).unwrap();
            assert_eq!(expected.degrees, actual.degrees);
            assert_eq!(expected.values, actual.values);

            // The subdivision and witness path must also recover one
            // common positive scale, including all zero coefficients.
            let (d, mut raw) = scaled_jacobian(degrees, &controls).unwrap();
            unscale_bernstein(d, &mut raw);
            let scale = raw
                .iter()
                .zip(&expected.values)
                .find(|(_, v)| !v.is_zero())
                .map(|(n, v)| BigRational::from_integer(n.clone()) / v)
                .unwrap();
            assert!(scale > BigRational::zero());
            for (n, v) in raw.into_iter().zip(&expected.values) {
                assert_eq!(BigRational::from_integer(n), v * &scale);
            }
        }
    }

    #[test]
    fn rational_product_preserves_all_bernstein_coefficients() {
        use super::{BigRational, TensorBernstein};
        let q = |n: i64, d: i64| BigRational::new(n.into(), d.into());
        let a = TensorBernstein::new([2, 0, 0], vec![q(1, 3), q(-2, 5), q(0, 1)]).unwrap();
        let b = TensorBernstein::new([1, 0, 0], vec![q(3, 7), q(1, 2)]).unwrap();
        let product = a.product(&b).unwrap();
        assert_eq!(product.degrees, [3, 0, 0]);
        assert_eq!(
            product.values,
            vec![q(1, 7), (q(1, 6) - q(12, 35)) / q(3, 1), q(-2, 15), q(0, 1)]
        );
    }

    fn first_order_cone() -> (Vec<[i64; 4]>, [usize; 3]) {
        let controls = (0..=1)
            .flat_map(|i| (0..=1).flat_map(move |j| (0..=1).map(move |k| [i, i * j, i * k, 1])))
            .collect();
        (controls, [1, 1, 1])
    }

    fn second_order_cone() -> (Vec<[i64; 4]>, [usize; 3]) {
        let controls = (0..=2)
            .flat_map(|i| {
                (0..=1).flat_map(move |j| {
                    (0..=1).map(move |k| {
                        let radial = i64::from(i == 2);
                        [radial, radial * j, radial * k, 1]
                    })
                })
            })
            .collect();
        (controls, [2, 1, 1])
    }

    #[test]
    fn first_order_point_face_quotient_has_no_zero_boundary_plane() {
        let (controls, degrees) = first_order_cone();
        assert!(
            !point_collapsed_quotient_has_zero_boundary_plane(degrees, &controls, 0, false)
                .unwrap()
        );
    }

    #[test]
    fn higher_order_point_face_quotient_detects_exact_boundary_zero() {
        let (controls, degrees) = second_order_cone();
        assert!(
            point_collapsed_quotient_has_zero_boundary_plane(degrees, &controls, 0, false).unwrap()
        );
    }
}
