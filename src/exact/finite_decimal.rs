//! Render a rational as a plain decimal without a unit or fixed grid.
//! Some replays have to change the origin of a host length before it
//! can pass through the usual dimensionless section reader.
use super::bezier::Q;
use num_bigint::BigInt;
use num_integer::Integer;
use num_traits::{Signed, Zero};

pub(crate) fn render(value: &Q) -> Option<String> {
    if value.is_integer() {
        return Some(value.to_integer().to_string());
    }
    // If a reduced denominator is 2^a 5^b, both exponents are below
    // its bit length. Any other prime leaves a nonzero remainder.
    let places = u32::try_from(value.denom().bits()).ok()?;
    let power = BigInt::from(10).pow(places);
    let (n, rem) = (value.numer().abs() * power).div_rem(value.denom());
    if !rem.is_zero() {
        return None;
    }
    let digits = usize::try_from(places).ok()?;
    let width = digits.checked_add(1)?;
    let mut text = format!("{n:0width$}");
    text.insert(text.len() - digits, '.');
    if value.is_negative() {
        text.insert(0, '-');
    }
    text.truncate(text.trim_end_matches('0').len());
    Some(text)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{curved_skeleton::decimal, json::parse};

    #[test]
    fn exact_decimal_round_trip_without_a_physical_grid() {
        let mut seed = 0x9b2c4_ff11u64;
        for i in 0..64 {
            seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1);
            let d = BigInt::from(5).pow((seed % 73) as u32) << i;
            let x = Q::new(BigInt::from(seed as i64), d);
            let text = render(&x).unwrap();
            assert_eq!(decimal(&parse(&text).unwrap()).unwrap(), x);
            assert!(render(&Q::new(1.into(), x.denom() * 3)).is_none());
        }
        assert_eq!(render(&Q::zero()).as_deref(), Some("0"));
        assert_eq!(
            render(&Q::new((-1).into(), 8.into())).as_deref(),
            Some("-0.125")
        );
    }
}
