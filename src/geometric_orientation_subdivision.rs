//! Close mixed-sign Bernstein hulls by exact restriction of their Jacobian.
//! Every accepted leaf proves one strict sign in its open interior. A leaf
//! boundary zero must belong to a zero stratum of the original closed span;
//! in particular an internal division plane cannot conceal a singularity.
use super::{is_substratum, maximal_zero_strata, unflat, BoundarySide, InteriorOrientation};
use crate::{exact::tensor_subdivision::split_axis_half, spatial_certificate::CertificateBudget};
use num_rational::BigRational as Q;
use num_traits::{Signed, Zero};

pub(super) fn orientation(degrees: [usize; 3], coefficients: &[Q]) -> Option<InteriorOrientation> {
    let original_zeros = maximal_zero_strata(degrees, coefficients);
    let budget = CertificateBudget::default();
    let mut leaves = budget.max_leaves;
    classify(
        degrees,
        coefficients,
        [[true; 2]; 3],
        &original_zeros,
        0,
        budget.max_depth,
        &mut leaves,
    )
}

fn classify(
    degrees: [usize; 3],
    coefficients: &[Q],
    boundary: [[bool; 2]; 3],
    original_zeros: &[Vec<BoundarySide>],
    depth: u8,
    max_depth: u8,
    leaves: &mut usize,
) -> Option<InteriorOrientation> {
    let positive = coefficients.iter().any(Signed::is_positive);
    let negative = coefficients.iter().any(Signed::is_negative);
    if !positive || !negative {
        let sign = match (positive, negative) {
            (true, false) => InteriorOrientation::Positive,
            (false, true) => InteriorOrientation::Negative,
            _ => return None,
        };
        if coefficients.iter().any(Zero::is_zero) {
            for mut sides in maximal_zero_strata(degrees, coefficients) {
                sides.retain(|s| boundary[s.axis][usize::from(s.upper)]);
                if !original_zeros
                    .iter()
                    .any(|allowed| is_substratum(allowed, &sides))
                {
                    return None;
                }
            }
        }
        return Some(sign);
    }
    // Opposite signs at two actual corners imply opposite signs on adjacent
    // open subsets by continuity; no finer Bernstein enclosure can fix it.
    let mut signs = [false; 2];
    for (i, c) in coefficients.iter().enumerate() {
        let p = unflat(i, degrees);
        if (0..3).all(|k| p[k] == 0 || p[k] == degrees[k]) && !c.is_zero() {
            signs[usize::from(c.is_positive())] = true;
        }
    }
    if signs == [true, true] || depth >= max_depth || *leaves < 2 {
        return None;
    }
    // Bisect each varying parameter in turn; splitting a constant axis would
    // duplicate the same certificate problem without tightening its bound.
    let axis = (0..3).map(|k| (usize::from(depth) + k) % 3).find(|&axis| {
        let stride = degrees[axis + 1..].iter().map(|n| n + 1).product::<usize>();
        coefficients
            .iter()
            .enumerate()
            .any(|(i, c)| (i / stride) % (degrees[axis] + 1) > 0 && *c != coefficients[i - stride])
    })?;
    *leaves -= 1;
    let (a, b) = split_axis_half(degrees, coefficients, axis).ok()?;
    let mut left = boundary;
    let mut right = boundary;
    left[axis][1] = false;
    right[axis][0] = false;
    let l = classify(
        degrees,
        &a,
        left,
        original_zeros,
        depth + 1,
        max_depth,
        leaves,
    )?;
    let r = classify(
        degrees,
        &b,
        right,
        original_zeros,
        depth + 1,
        max_depth,
        leaves,
    )?;
    (l == r).then_some(l)
}
