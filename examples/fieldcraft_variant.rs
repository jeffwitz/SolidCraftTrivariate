//! Replay detached variants with the same code as the SolidCraft plugin.
use solidcraft_trivariate::{
    json::{object, parse, Json},
    section_patches::{dimensions, NativeFeature},
};
use std::io::Write;
fn main() -> Result<(), Box<dyn std::error::Error>> {
    let args: Vec<_> = std::env::args().skip(1).collect();
    if let [flag, input] = args.as_slice() {
        if flag == "--dimensions" {
            let source = NativeFeature::from_json(&parse(&std::fs::read_to_string(input)?)?)?;
            let items = dimensions::dimensions(&source)?
                .into_iter()
                .map(|d| {
                    object([
                        ("key", Json::String(d.key)),
                        ("comment", Json::String(d.comment)),
                        ("value", Json::Number(d.mm.to_string())),
                    ])
                })
                .collect();
            println!("{}", Json::Array(items));
            return Ok(());
        }
    }
    let [input, output, changes] = args.as_slice() else {
        return Err("expected source, new file and changes".into());
    };
    let json = parse(&std::fs::read_to_string(input)?)?;
    let source = NativeFeature::from_json(&json)?;
    let variant = dimensions::replay(&source, parse(changes)?)?;
    let mut file = std::fs::File::create_new(output)?;
    file.write_all(variant.revision().0.as_bytes())?;
    Ok(())
}
