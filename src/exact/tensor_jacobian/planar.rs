//! Exact planar Gram forms and determinant on the same elevation as the
//! original rational products. Work in powers until the final common lift.
use super::{
    accumulate_product, change_basis, coefficient_count, integer_jet, integer_minor, sparse,
    BigInt, IntegerTerms, Zero,
};
use crate::exact::{tensor_subdivision::IntegerNet as Net, vector::Coefficient};
type Result<T> = std::result::Result<T, &'static str>;

/// X and Y are homogeneous planar coordinates. Let U and V be the
/// two columns of W² J. Return U.U, V.V, U.V, det(U,V) and W^4, all at
/// degree [4a,4b]. Keeping the complete degree is part of the proof.
pub(crate) fn nets<C: Coefficient>([a, b]: [usize; 2], c: &[[C; 4]]) -> Result<[Net; 5]> {
    let base = [a, b, 0];
    if a == 0
        || b == 0
        || coefficient_count(base)? != c.len()
        || c.iter()
            .any(|h| h[3].cmp(&C::zero()) != std::cmp::Ordering::Greater)
    {
        return Err("invalid rational section net");
    }
    let full = [
        a.checked_mul(4).ok_or("section degree overflow")?,
        b.checked_mul(4).ok_or("section degree overflow")?,
        0,
    ];
    let count = coefficient_count(full)?;
    let half = [2 * a, 2 * b, 0];
    let jet = integer_jet(base, c, Into::into);
    // W P_a - P W_a. The last column stores the undifferentiated
    // homogeneous component. Translation cancels before any squaring.
    let axis = |k, dir| integer_minor(&jet, k, 3, [dir, 3], half);
    let (x, y) = (axis(0, 0)?, axis(1, 0)?);
    let (u, v) = (axis(0, 1)?, axis(1, 1)?);
    let w = &jet[3][3];
    let mut sq = vec![BigInt::zero(); coefficient_count(half)?];
    accumulate_product(&mut sq, half, w, w, true);
    let w2 = sparse(half, sq);
    let form = |p: &IntegerTerms,
                q: &IntegerTerms,
                other: Option<(&IntegerTerms, &IntegerTerms, bool)>| {
        let mut values = vec![BigInt::zero(); count];
        accumulate_product(&mut values, full, p, q, true);
        if let Some((r, s, positive)) = other {
            accumulate_product(&mut values, full, r, s, positive);
        }
        change_basis(&mut values, full, true);
        Net::from_binomial(full, values)
    };
    Ok([
        form(&x, &x, Some((&y, &y, true)))?,
        form(&u, &u, Some((&v, &v, true)))?,
        form(&x, &u, Some((&y, &v, true)))?,
        form(&x, &v, Some((&y, &u, false)))?,
        form(&w2, &w2, None)?,
    ])
}
