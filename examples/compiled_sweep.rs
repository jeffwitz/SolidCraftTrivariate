//! Explicit native compiler and STEP readback. Write stdout only after success.
use solidcraft_trivariate::{json::parse, section_patches::NativeFeature};

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let args: Vec<_> = std::env::args().skip(1).collect();
    let input = parse(&std::io::read_to_string(std::io::stdin())?)?;
    match args.as_slice() {
        [cmd, contour, kind, n, d] if cmd == "rim" => {
            use solidcraft_trivariate::edge_ops::{EdgeOperation, RationalMeasure};
            let mut feature = NativeFeature::from_json(&input)?;
            let size = RationalMeasure {
                numerator: n.parse()?,
                denominator: d.parse()?,
            };
            let op = match kind.as_str() {
                "fillet" => Some(EdgeOperation::Fillet { radius_mm: size }),
                "chamfer" => Some(EdgeOperation::Chamfer {
                    setback_first_mm: size,
                    setback_second_mm: size,
                }),
                _ => return Err("expected fillet or chamfer".into()),
            };
            feature.set_sweep_rim(contour, op)?;
            println!("{}", feature.to_json());
        }
        [cmd, contour] if cmd == "unrim" => {
            let mut feature = NativeFeature::from_json(&input)?;
            feature.set_sweep_rim(contour, None)?;
            println!("{}", feature.to_json());
        }
        [cmd, id] if cmd == "compile" && !id.is_empty() => {
            let feature = NativeFeature::compile_sweep(id.clone(), input)?;
            println!("{}", feature.to_json());
        }
        [cmd] if cmd == "step" => {
            let feature = NativeFeature::from_json(&input)?;
            print!("{}", feature.body().export_step_split_edges()?);
        }
        _ => return Err(
            "usage: compiled_sweep compile ID < recipe.json | compiled_sweep (step | rim CONTOUR fillet|chamfer NUM DEN | unrim CONTOUR) < feature.json"
                .into(),
        ),
    }
    Ok(())
}
