//! Stored-net certificate for a boundary-singular rectangular section sweep.
use crate::{
    bracket::BracketBlock,
    exact::{
        polynomial::divide_tensor_bernstein_boundary, spline_tensor::index,
        tensor_jacobian::homogeneous_jacobian_coefficients,
    },
    incidence::BlockSide,
};
use num_traits::Zero;

/// Every axial slice must have a rectangular, bijective affine transverse
/// map. Common weights across each control layer preserve separability.
/// Consistent nonzero width signs in its Bernstein controls then keep both
/// widths nonzero throughout. Height depends only on the axial parameter.
/// Thus a positive interior Jacobian forces strictly monotone height and
/// disjoint slices, giving global injectivity, including both end faces.
pub(super) fn singular_side(block: &BracketBlock) -> Option<BlockSide> {
    let a = block.degrees.iter().position(|&degree| degree == 2)?;
    let b = (a + 1) % 3;
    let c = (a + 2) % 3;
    if block.degrees[b] != 1 || block.degrees[c] != 1 || block.controls.len() != 12 {
        return None;
    }
    let shape = block.degrees.map(|degree| degree + 1);
    let at = |i, j, k| {
        let mut ijk = [0; 3];
        ijk[a] = i;
        ijk[b] = j;
        ijk[c] = k;
        block.controls[index(shape, ijk)]
    };
    let mut transverse = None;
    let mut heights = [[0_i64; 4]; 3];
    for (i, start) in heights.iter_mut().enumerate() {
        let [p, u, v, uv] = [at(i, 0, 0), at(i, 1, 0), at(i, 0, 1), at(i, 1, 1)];
        if p[3] <= 0 || [u, v, uv].iter().any(|q| q[3] != p[3]) {
            return None;
        }
        let edge_axis = |q: [i64; 4]| {
            let mut varying = (0..3).filter(|&j| p[j] != q[j]);
            let axis = varying.next()?;
            varying
                .next()
                .is_none()
                .then_some((axis, q[axis].cmp(&p[axis])))
        };
        let ub = edge_axis(u)?;
        let vc = edge_axis(v)?;
        if ub.0 == vc.0
            || transverse
                .replace((ub, vc))
                .is_some_and(|axes| axes != (ub, vc))
            || (0..3).any(|j| {
                i128::from(uv[j]) + i128::from(p[j]) != i128::from(u[j]) + i128::from(v[j])
            })
        {
            return None;
        }
        *start = p;
    }
    let (u, v) = transverse?;
    let z = 3 - u.0 - v.0;
    let equal_height = |p: [i64; 4], q: [i64; 4]| {
        i128::from(p[z]) * i128::from(q[3]) == i128::from(q[z]) * i128::from(p[3])
    };
    let upper = match (
        equal_height(heights[0], heights[1]),
        equal_height(heights[1], heights[2]),
    ) {
        (true, false) => false,
        (false, true) => true,
        _ => return None,
    };
    let (degrees, coefficients) =
        homogeneous_jacobian_coefficients(block.degrees, &block.controls).ok()?;
    let (_, quotient) = divide_tensor_bernstein_boundary(degrees, &coefficients, a, upper).ok()?;
    quotient
        .iter()
        .all(|q| q > &num_rational::BigRational::zero())
        .then(|| BlockSide {
            block: block.id.clone(),
            axis: a,
            upper,
        })
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn rectangular_chart_requires_ordered_sections_and_positive_interior_orientation() {
        let controls = (0..2)
            .flat_map(|x| {
                (0..2).flat_map(move |y| {
                    [(0, 1, 0), (1, 1, 0), (1, 2, 1)].map(move |(z, w, inset)| {
                        [
                            (x * 8 + (1 - 2 * x) * inset) * w,
                            (y * 6 + (1 - 2 * y) * inset) * w,
                            z * w,
                            w,
                        ]
                    })
                })
            })
            .collect();
        let base = BracketBlock {
            id: "chart".into(),
            degrees: [1, 1, 2],
            controls,
        };
        let face = singular_side(&base).unwrap();
        assert_eq!((face.axis, face.upper), (2, true));
        let mut crossed = base.clone();
        for p in &mut crossed.controls {
            p[0] = -p[0];
        }
        assert!(singular_side(&crossed).is_none());
        let mut distorted = base.clone();
        distorted.controls[10][0] += 1;
        assert!(singular_side(&distorted).is_none());
        let mut uneven_weights = base;
        uneven_weights.controls[2] = uneven_weights.controls[2].map(|v| v * 2);
        assert!(singular_side(&uneven_weights).is_none());
    }
}
