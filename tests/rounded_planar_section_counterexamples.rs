use num_bigint::BigInt;
use num_rational::BigRational;
use solidcraft_trivariate::{
    json::{self, Json},
    rounded_planar_section::{certify_rounded_planar_section, RoundedPlanarBlock},
};
use std::str::FromStr;

#[test]
fn a_one_unit_shared_side_control_mismatch_is_refused_from_the_saved_input() {
    let document = json::parse(include_str!(
        "counterexamples/rounded_planar_section_side_mismatch.json"
    ))
    .expect("counterexample fixture is valid JSON");
    let blocks = document
        .field("blocks")
        .expect("fixture has blocks")
        .items()
        .expect("blocks is an array")
        .iter()
        .map(parse_block)
        .collect::<Vec<_>>();

    assert!(certify_rounded_planar_section(&blocks).is_err());
}

fn parse_block(value: &Json) -> RoundedPlanarBlock {
    let degrees = value
        .field("degrees")
        .expect("block has degrees")
        .items()
        .expect("degrees is an array");
    let degrees = [
        degrees[0].number().expect("degree is an integer"),
        degrees[1].number().expect("degree is an integer"),
    ];
    let controls = value
        .field("controls")
        .expect("block has controls")
        .items()
        .expect("controls is an array")
        .iter()
        .map(|control| {
            let components = control.items().expect("control is an array");
            std::array::from_fn(|index| parse_rational(&components[index]))
        })
        .collect();
    RoundedPlanarBlock { degrees, controls }
}

fn parse_rational(value: &Json) -> BigRational {
    let text = match value {
        Json::String(text) | Json::Number(text) => text,
        _ => panic!("rational component is an integer or n/d string"),
    };
    if let Some((numerator, denominator)) = text.split_once('/') {
        BigRational::new(
            BigInt::from_str(numerator).expect("valid numerator"),
            BigInt::from_str(denominator).expect("valid denominator"),
        )
    } else {
        BigRational::from_integer(BigInt::from_str(text).expect("valid integer"))
    }
}
