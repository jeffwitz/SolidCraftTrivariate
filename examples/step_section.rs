//! Optional STEP inspector adapter. Only existing native section constructors are used.
use solidcraft_trivariate::{
    exact::bezier::Q,
    section_patches::{
        section_recipe_from_spans, sketch_quarter_arc, BlindPocketRequest, CircularBlindPocket,
        NativeFeature, PocketEntry, PocketFrame,
    },
    tolerance::{approx_mm, QUANTUM},
};
use std::io::Write;

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let mut args = std::env::args().skip(1);
    let output = args.next().ok_or("expected new output directory")?;
    if output == "--chamfer" || output == "--depth" {
        return edit(&output, args);
    }
    let identity = args.next().ok_or("missing source identity")?;
    let height = args.next().ok_or("expected extrusion height")?.parse()?;
    let mut blind = None;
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
            "blind" if blind.is_none() => blind = Some((id, [x, y, number()?, number()?])),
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
    let mut f = NativeFeature::new(identity.clone(), recipe)?;
    if let Some((entity, values)) = blind {
        let [x, y, radius, depth] = values.map(quantize);
        let q = |x: i32| Q::from_integer(x.into());
        let op = f
            .body()
            .boundary_regions
            .iter()
            .find(|r| r.feature == "end")
            .ok_or("missing cap")?
            .lineage
            .field("operation_id")?;
        f.blind_pocket(BlindPocketRequest {
            pocket: CircularBlindPocket {
                contour: "import-pocket".into(),
                operation_id: "import-pocket-op".into(),
                entity: entity.clone(),
                centre: [x?, y?],
                radius: radius?,
                depth: depth?,
                entry: PocketEntry::Upper,
            },
            frame: PocketFrame {
                origin: [q(0), q(0), q(0)],
                x_axis: [q(1), q(0), q(0)],
                y_axis: [q(0), q(1), q(0)],
                normal: [q(0), q(0), q(1)],
            },
            sketch_feature: format!("{identity}/{entity}"),
            entities: vec![entity],
            host_entry_face: format!("{identity}/end"),
            entry_face_identity: format!(r#"[{},"cap_end",null]"#, op),
            entry_region: None,
            target_parent_hint: None,
        })?;
    }
    report_import(&f)?;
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
    Ok(())
}

fn quantize(x: f64) -> Result<Q, &'static str> {
    let n = (x * QUANTUM.denominator as f64 / QUANTUM.numerator as f64).round();
    if !n.is_finite() || n.abs() >= i64::MAX as f64 {
        return Err("invalid length");
    }
    Ok(Q::new(
        ((n as i128) * QUANTUM.numerator).into(),
        QUANTUM.denominator.into(),
    ))
}

fn edit(
    output: &str,
    args: impl Iterator<Item = String>,
) -> Result<(), Box<dyn std::error::Error>> {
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
        return Err("positive edit size required".into());
    }
    if output == "--depth" {
        let mut request = f
            .edits()
            .iter()
            .filter_map(|e| e.operation.blind_pocket())
            .find(|r| r.pocket.contour == contour)
            .ok_or("unknown pocket")?
            .clone();
        request.pocket.depth = Q::new(amount.numerator.into(), amount.denominator.into());
        f.replace_blind_pocket(&contour, request)?;
        return save(f, &dest);
    }
    f.cap_edit(
        &contour,
        true,
        EdgeOperation::Chamfer {
            setback_first_mm: amount,
            setback_second_mm: amount,
        },
    )?;
    save(f, &dest)
}

// Only unedited import maps are in the degree range of RationalBezierMap.
// Later native operations (e.g. rim chamfers) may elevate geometry beyond it.
fn report_import(f: &NativeFeature) -> Result<(), Box<dyn std::error::Error>> {
    let rule = solidcraft_trivariate::elasticity::gauss(16)?;
    let mut volume = 0.;
    let mut moment = [0.; 3];
    for parent in &f.body().parents {
        for cell in parent.extract_bezier().map_err(|e| format!("{e:?}"))? {
            let block = cell.block;
            let map = solidcraft_trivariate::RationalBezierMap::new(
                block.degrees,
                block.controls.iter().map(|p| p.map(|x| x as f64)).collect(),
            )?;
            let (dv, dm) = solidcraft_trivariate::nurbs_space::volume_moments(&map, &rule)?;
            volume += dv;
            for (m, x) in moment.iter_mut().zip(dm) {
                *m += x;
            }
        }
    }
    let [x, y, z] = moment.map(|m| m / volume);
    println!(
        "{} {} {volume} {x} {y} {z}",
        QUANTUM.numerator as f64 / QUANTUM.denominator as f64,
        approx_mm()
    );
    Ok(())
}
