//! Offline extraction from recipe data, independent of the host STEP.
use solidcraft_trivariate::{
    json::parse,
    section_patches::{
        quality::refined_section, search::plan_with_bridges, section_recipe_from_spans,
    },
};
fn main() -> Result<(), Box<dyn std::error::Error>> {
    for name in std::env::args().skip(1) {
        let cells = parse(&std::fs::read_to_string(format!("{name}.cells.json"))?)?;
        let mut parts = vec![];
        for (i, c) in cells.items()?.iter().enumerate() {
            let body = if let Ok(rows) = c.field("spans") {
                let mut spans = vec![];
                for curve in rows.items()? {
                    let mut points = vec![];
                    for p in curve.items()? {
                        let [x, y, w] = p.items()? else { panic!() };
                        points.push([x.number()?, y.number()?, w.number()?]);
                    }
                    spans.push(points);
                }
                let ids = (0..spans.len())
                    .map(|k| format!("s{k}"))
                    .collect::<Vec<_>>();
                let recipe = section_recipe_from_spans(&spans, &ids, 1.0, "cell")?;
                refined_section(&recipe).map_err(|e| format!("{e:?}"))?.body
            } else {
                let body = plan_with_bridges(c)
                    .map_err(|e| format!("{e:?}"))?
                    .refined
                    .body;
                println!("matching {:?}", body.conforming_partition_shape(4096));
                if name == "M" {
                    assert!(body.conforming_partition_shape(4096).is_err());
                }
                body
            };
            body.validate_interface_orientation().unwrap();
            println!(
                "{name} {i} parents {} spans {}",
                body.parents.len(),
                body.validate_structure().unwrap().spans
            );
            std::fs::write(format!("{name}.{i}.body.json"), body.to_json().to_string())?;
            let mut tiles = vec![];
            for p in &body.parents {
                for c in p.extract_bezier().unwrap() {
                    let b = c.block;
                    let controls: Vec<_> = b
                        .controls
                        .iter()
                        .step_by(b.degrees[2] + 1)
                        .map(|p| [p[0], p[1], p[3]])
                        .collect();
                    assert_eq!(b.degrees[2], 1);
                    assert_eq!(p.shape[2], 2);
                    let bounds = c
                        .domain
                        .map(|iv| iv.map(|q| [q.numerator(), q.denominator()]));
                    tiles.push(format!(
                        r#"{{"id":"{}","d":{:?},"domain":{:?},"net":{:?}}}"#,
                        p.id, b.degrees, bounds, controls
                    ));
                }
            }
            parts.push(format!("[{}]", tiles.join(",")));
        }
        std::fs::write(
            format!("{name}.tiles.json"),
            format!("[{}]", parts.join(",")),
        )?;
    }
    Ok(())
}
