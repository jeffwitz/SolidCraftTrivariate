//! Checked integer vector predicates shared by geometric constructors.

/// Compute the exact three-dimensional cross product without wrapping.
pub fn cross3_i128(a: [i128; 3], b: [i128; 3]) -> Result<[i128; 3], &'static str> {
    Ok([
        a[1].checked_mul(b[2])
            .and_then(|value| value.checked_sub(a[2].checked_mul(b[1])?))
            .ok_or("exact vector cross product overflow")?,
        a[2].checked_mul(b[0])
            .and_then(|value| value.checked_sub(a[0].checked_mul(b[2])?))
            .ok_or("exact vector cross product overflow")?,
        a[0].checked_mul(b[1])
            .and_then(|value| value.checked_sub(a[1].checked_mul(b[0])?))
            .ok_or("exact vector cross product overflow")?,
    ])
}
