//! Optional STEP inspector adapter. Only existing native section constructors are used.
use solidcraft_trivariate::{
    section_patches::{section_recipe_from_spans, sketch_quarter_arc, NativeFeature},
    tolerance::{approx_mm, QUANTUM},
};
use std::io::Write;

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let mut args = std::env::args().skip(1);
    let output = args.next().ok_or("expected new output directory")?;
    if output == "--chamfer" {
        use solidcraft_trivariate::edge_ops::{EdgeOperation, RationalMeasure};
        let [input, dest, contour, size]: [String; 4] = args
            .collect::<Vec<_>>()
            .try_into()
            .map_err(|_| "expected FEATURE NEW_DIR CONTOUR SIZE_NM")?;
        let source = std::fs::read_to_string(input)?;
        let mut f = NativeFeature::from_json(&solidcraft_trivariate::json::parse(&source)?)?;
        let amount = RationalMeasure {
            numerator: size
                .parse::<i128>()?
                .checked_mul(QUANTUM.numerator)
                .ok_or("size overflow")?,
            denominator: QUANTUM.denominator,
        };
        if amount.numerator <= 0 {
            return Err("positive chamfer size required".into());
        }
        f.cap_edit(
            &contour,
            true,
            EdgeOperation::Chamfer {
                setback_first_mm: amount,
                setback_second_mm: amount,
            },
        )?;
        return save(f, &dest);
    }
    let identity = args.next().ok_or("missing source identity")?;
    let height = args.next().ok_or("expected extrusion height")?.parse()?;
    let mut ids = Vec::new();
    let mut spans = Vec::new();
    while let Some(kind) = args.next() {
        let id = args.next().ok_or("missing source identity")?;
        let mut number = || -> Result<f64, Box<dyn std::error::Error>> {
            Ok(args.next().ok_or("missing coordinate")?.parse()?)
        };
        let (x, y) = (number()?, number()?);
        match kind.as_str() {
            "line" => {
                spans.push(vec![[x, y, 1.], [number()?, number()?, 1.]]);
                ids.push(id);
            }
            "circle" => {
                let r = number()?;
                if !r.is_finite() || r <= 0. {
                    return Err("invalid radius".into());
                }
                let points = [[x + r, y], [x, y + r], [x - r, y], [x, y - r]];
                for i in 0..4 {
                    spans.push(sketch_quarter_arc([x, y], points[i], points[(i + 1) % 4])?);
                    ids.push(id.clone());
                }
            }
            _ => return Err("unsupported edge".into()),
        }
    }
    let recipe = section_recipe_from_spans(&spans, &ids, height, "import")?;
    let f = NativeFeature::new(identity, recipe)?;
    save(f, &output)
}

fn save(f: NativeFeature, output: &str) -> Result<(), Box<dyn std::error::Error>> {
    let (definition, revision) = f.revision();
    let replay = NativeFeature::from_json(&solidcraft_trivariate::json::parse(&definition)?)?;
    if replay.definition_body()?.to_json() != f.body().to_json() {
        return Err("native replay mismatch".into());
    }
    let step = f.body().export_step_split_edges()?;
    let dir = std::path::Path::new(&output);
    std::fs::create_dir(dir)?;
    for (name, data) in [
        ("feature.json", definition),
        ("revision.sha256", revision),
        ("local.step", step),
    ] {
        std::fs::File::create_new(dir.join(name))?.write_all(data.as_bytes())?;
    }
    println!(
        "{} {}",
        QUANTUM.numerator as f64 / QUANTUM.denominator as f64,
        approx_mm()
    );
    Ok(())
}
