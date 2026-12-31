//! Read an exact block list and print a whole-section certificate or refusal.
use num_bigint::BigInt;
use num_rational::BigRational;
use solidcraft_trivariate::{
    json::{self, Json},
    rounded_planar_section::{certify_rounded_planar_section, RoundedPlanarBlock},
};
use std::{error::Error, fs, str::FromStr};

fn main() -> Result<(), Box<dyn Error>> {
    let path = std::env::args()
        .nth(1)
        .ok_or("usage: certify_rounded_planar_section FILE")?;
    let source = fs::read_to_string(path)?;
    let document = json::parse(&source)?;
    let blocks = parse_blocks(&document)?;
    match certify_rounded_planar_section(&blocks) {
        Ok(certificate) => {
            println!(
                "CERTIFIED blocks={} loops={} holes={} max_control_polygon_aspect_ratio={:.9}",
                certificate.block_count,
                certificate.boundary_loop_count,
                certificate.hole_count,
                certificate.maximum_control_polygon_aspect_ratio,
            );
            Ok(())
        }
        Err(error) => {
            eprintln!("REFUSED {error}");
            std::process::exit(2)
        }
    }
}

fn parse_blocks(document: &Json) -> Result<Vec<RoundedPlanarBlock>, Box<dyn Error>> {
    document.keys(&["blocks"])?;
    document
        .field("blocks")?
        .items()?
        .iter()
        .map(parse_block)
        .collect()
}

fn parse_block(record: &Json) -> Result<RoundedPlanarBlock, Box<dyn Error>> {
    record.keys(&["degrees", "controls"])?;
    let degrees = record.field("degrees")?.items()?;
    if degrees.len() != 2 {
        return Err("a block needs exactly two degrees".into());
    }
    let degrees = [degrees[0].number()?, degrees[1].number()?];
    let controls = record
        .field("controls")?
        .items()?
        .iter()
        .map(parse_control)
        .collect::<Result<Vec<_>, _>>()?;
    Ok(RoundedPlanarBlock { degrees, controls })
}

fn parse_control(value: &Json) -> Result<[BigRational; 3], Box<dyn Error>> {
    let components = value.items()?;
    if components.len() != 3 {
        return Err("a homogeneous planar control needs X, Y and W".into());
    }
    Ok([
        parse_rational(&components[0])?,
        parse_rational(&components[1])?,
        parse_rational(&components[2])?,
    ])
}

fn parse_rational(value: &Json) -> Result<BigRational, Box<dyn Error>> {
    let text = match value {
        Json::String(text) | Json::Number(text) => text,
        _ => return Err("control components must be exact integer or n/d text".into()),
    };
    let parsed = if let Some((numerator, denominator)) = text.split_once('/') {
        let numerator = BigInt::from_str(numerator)?;
        let denominator = BigInt::from_str(denominator)?;
        if denominator == BigInt::from(0) {
            return Err("rational denominator must be nonzero".into());
        }
        BigRational::new(numerator, denominator)
    } else {
        BigRational::from_integer(BigInt::from_str(text)?)
    };
    Ok(parsed)
}
