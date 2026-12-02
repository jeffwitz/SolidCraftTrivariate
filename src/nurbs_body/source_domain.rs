//! Exact composition of the legacy oriented source-curve interval.

use super::codec;
use crate::json::{object, Json};
use num_rational::BigRational as Q;
use num_traits::{One, ToPrimitive, Zero};

fn read(value: &Json) -> Result<Q, &'static str> {
    let n: i128 = value.field("numerator")?.number()?;
    let d: i128 = value.field("denominator")?.number()?;
    if d <= 0 {
        return Err("invalid source-domain denominator");
    }
    Ok(Q::new(n.into(), d.into()))
}

fn write(value: &Q) -> Result<Json, &'static str> {
    let n = value
        .numer()
        .to_i128()
        .ok_or("source-domain numerator overflow")?;
    let d = value
        .denom()
        .to_i128()
        .ok_or("source-domain denominator overflow")?;
    Ok(object([
        ("numerator", codec::number(n)),
        ("denominator", codec::number(d)),
    ]))
}

/// Each endpoint is expressed in the previous region's normalized source
/// parameter. Reversed intervals are intentional; entity/span fields persist.
pub(crate) fn compose(domain: Json, parameters: [Q; 2]) -> Result<Json, &'static str> {
    if parameters.iter().any(|t| t < &Q::zero() || t > &Q::one()) {
        return Err("source-domain restriction lies outside its semantic region");
    }
    let [start, end] = domain.field("oriented_subinterval")?.items()? else {
        return Err("invalid source-domain oriented interval");
    };
    let (start, end) = (read(start)?, read(end)?);
    let mapped = parameters.map(|t| &start + t * (&end - &start));
    let Json::Object(mut fields) = domain else {
        return Err("invalid source-domain metadata");
    };
    fields.insert(
        "oriented_subinterval".into(),
        Json::Array(mapped.iter().map(write).collect::<Result<Vec<_>, _>>()?),
    );
    if fields.contains_key("orientation_reversed") {
        fields.insert(
            "orientation_reversed".into(),
            Json::Bool(mapped[1] < mapped[0]),
        );
    }
    Ok(Json::Object(fields))
}
