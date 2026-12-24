//! Diagnostic matched control on the same saved geometry, if finite.
use solidcraft_trivariate::{json::parse, nurbs_body::NurbsBody};
fn main() -> Result<(), Box<dyn std::error::Error>> {
    for k in std::env::args().skip(1) {
        let b = NurbsBody::from_json(&parse(&std::fs::read_to_string(format!(
            "{k}.native.json"
        ))?)?)?;
        let mut classes = std::collections::BTreeMap::new();
        for p in &b.parents {
            for c in p.extract_bezier().unwrap() {
                let class = c.map_class()?;
                *classes.entry(format!("{:?}", class)).or_insert(0) += 1;
            }
        }
        println!("{k} {classes:?}");
        let Ok(cells) = b.certified_spans(4096) else {
            println!("{k} no matching control");
            continue;
        };
        let mut groups = [vec![], vec![]];
        for cell in &cells {
            if cell.bounds[2][0].numerator() != 0 {
                continue;
            }
            let c = &cell.source;
            assert_eq!(c.domain, cell.bounds);
            let m = &c.block;
            let controls: Vec<_> = m
                .controls
                .iter()
                .step_by(m.degrees[2] + 1)
                .map(|p| [p[0], p[1], p[3]])
                .collect();
            let i = usize::from(c.parent_id.starts_with("post"));
            groups[i].push(format!(r#"{{"d":{:?},"net":{:?}}}"#, m.degrees, controls));
        }
        let parts: Vec<_> = groups
            .iter()
            .filter(|g| !g.is_empty())
            .map(|g| format!("[{}]", g.join(",")))
            .collect();
        println!("{k} {} conforming cells", cells.len());
        std::fs::write(
            format!("{k}.matched.json"),
            format!("[{}]", parts.join(",")),
        )?;
    }
    Ok(())
}
