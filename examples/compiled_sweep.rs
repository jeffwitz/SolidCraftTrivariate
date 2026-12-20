//! Explicit native compiler and STEP readback. Write stdout only after success.
use solidcraft_trivariate::{json::parse, section_patches::NativeFeature};

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let args: Vec<_> = std::env::args().skip(1).collect();
    let input = parse(&std::io::read_to_string(std::io::stdin())?)?;
    match args.as_slice() {
        [cmd, id] if cmd == "compile" && !id.is_empty() => {
            let feature = NativeFeature::compile_sweep(id.clone(), input)?;
            println!("{}", feature.to_json());
        }
        [cmd] if cmd == "step" => {
            let feature = NativeFeature::from_json(&input)?;
            print!("{}", feature.body().export_step_split_edges()?);
        }
        _ => return Err(
            "usage: compiled_sweep compile ID < recipe.json | compiled_sweep step < feature.json"
                .into(),
        ),
    }
    Ok(())
}
