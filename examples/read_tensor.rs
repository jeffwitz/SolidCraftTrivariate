//! Replay native parent records at checked 128-bit width.
//! Parent evaluation and extraction do not qualify body incidence or STEP.
use solidcraft_trivariate::{
    json::parse,
    nurbs_body::codec::{parent_json, parse_tensor_parent},
    nurbs_volume::WideNurbsVolume,
};

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let mut files = 0;
    for file in std::env::args().skip(1) {
        let doc = parse(&std::fs::read_to_string(&file)?)?;
        let records = doc.field("parents")?.items()?;
        if records.is_empty() {
            return Err("empty body".into());
        }
        let (mut spans, mut wide) = (0, 0);
        for item in records {
            let p: WideNurbsVolume = parse_tensor_parent(item)?;
            if &parent_json(&p) != item {
                return Err("changed parent".into());
            }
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
            records.len()
        );
        files += 1;
    }
    if files == 0 {
        return Err("expected native body JSON paths".into());
    }
    Ok(())
}
