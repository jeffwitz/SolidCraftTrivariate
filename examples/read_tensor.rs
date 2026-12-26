//! Check complete native incidence and tensor records at signed 128-bit width.
//! Structural checks alone do not qualify injectivity or STEP.
use solidcraft_trivariate::{json::parse, nurbs_body::WideNurbsBody};

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let mut files = 0;
    for file in std::env::args().skip(1) {
        let doc = parse(&std::fs::read_to_string(&file)?)?;
        let body = WideNurbsBody::from_json(&doc)?;
        body.validate_interface_orientation()?;
        if body.to_json() != doc {
            return Err("changed native body".into());
        }
        let (mut spans, mut wide) = (0, 0);
        for p in &body.parents {
            if p.controls
                .iter()
                .flatten()
                .any(|&v| i64::try_from(v).is_err())
            {
                wide += 1;
            }
            let bounds = p.domain().map_err(|e| format!("{e:?}"))?;
            p.evaluate(bounds.map(|x| x[0]))
                .map_err(|e| format!("{e:?}"))?;
            spans += p.extract_bezier().map_err(|e| format!("{e:?}"))?.len();
        }
        println!(
            "{file} {} parents {wide} above i64 {spans} spans",
            body.parents.len()
        );
        files += 1;
    }
    if files == 0 {
        return Err("expected native body JSON paths".into());
    }
    Ok(())
}
