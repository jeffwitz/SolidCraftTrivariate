//! Solve one benchmark case with the native volume IGA of FieldCraft and export its STEP file.
//! Copy to `crates/engine/examples/` of the paired FieldCraft fork, then run
//! `cargo run --release -p fieldcraft-engine --example fieldcraft_case -- CASE.json HISTORY.json OUT.step`.
use fieldcraft_engine::Session;
use serde_json::{Value, json};
use std::time::Instant;

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let a: Vec<String> = std::env::args().skip(1).collect();
    let read = |p: &str| -> Result<Value, Box<dyn std::error::Error>> { Ok(serde_json::from_str(&std::fs::read_to_string(p)?)?) };
    let (case, history) = (read(&a[0])?, read(&a[1])?);
    let path = std::env::temp_dir().join(format!("case_{}.sc", std::process::id()));
    std::fs::write(&path, fieldcraft_geometry::script_design(&history["script"].to_string())?)?;
    let mut s = Session::default();
    s.execute("geometry.open", &json!({"path": path}))?;
    std::fs::remove_file(&path)?;
    let volume = s.design.as_deref().ok_or("no design")?.bodies[0].measure()?.volume;
    let faces = |f: &Value| -> Vec<Value> { f.as_array().into_iter().flatten().map(|x| json!({"body": "Body1", "face": x})).collect() };
    let mut script = vec![
        json!({"command": "model.set.create", "params": {"name": "PART", "geometry": [{"body": "Body1"}]}}),
        json!({"command": "model.material.create", "params": {"name": "M", "elastic": {"type": "isotropic", "young": case["young"], "poisson": case["poisson"]}}}),
        json!({"command": "model.section.create", "params": {"name": "Solid", "set": "PART", "material": "M", "kind": {"type": "solid"}}}),
    ];
    // sets: {name: [faces]}
    for (name, f) in case["sets"].as_object().ok_or("sets")? {
        script.push(json!({"command": "model.set.create", "params": {"name": name, "geometry": faces(f)}}));
    }
    let mut steps = vec![];
    for step in case["steps"].as_array().ok_or("steps")? {
        let name = step["name"].as_str().ok_or("step name")?;
        let (mut bcs, mut loads) = (vec![], vec![]);
        for (i, b) in step["supports"].as_array().ok_or("supports")?.iter().enumerate() {
            let id = format!("{name}_b{i}");
            let mut v = b["values"].as_array().ok_or("values")?.clone();
            v.resize(6, Value::Null);
            script.push(json!({"command": "model.boundary_condition.create", "params": {"name": id, "type": "displacement", "target": {"set": b["set"]}, "values": v}}));
            bcs.push(id);
        }
        for (i, l) in step["loads"].as_array().ok_or("loads")?.iter().enumerate() {
            let id = format!("{name}_l{i}");
            script.push(json!({"command": "model.load.create", "params": if l["pressure"].is_null() {
                json!({"name": id, "type": "force", "target": {"set": l["set"]}, "vector": l["force"], "distribution": "total"})
            } else { json!({"name": id, "type": "pressure", "set": l["set"], "magnitude": l["pressure"]}) }}));
            loads.push(id);
        }
        script.push(json!({"command": "model.step.create", "params": {"name": name, "procedure": {"type": "static"}, "boundary_conditions": bcs, "loads": loads}}));
        steps.push(name.to_string());
    }
    s.run_script(&json!(script))?;
    let _ = std::fs::remove_file(&a[2]);
    s.execute("geometry.export.step", &json!({"path": a[2]}))?;
    println!("{}", json!({"case": case["name"], "volume": volume}));
    for step in &steps {
        for run in case["iga"].as_array().ok_or("iga")? {
            let t = Instant::now();
            let row = match s.execute("solve.static.iga", &json!({"step": step, "spacing": run["spacing"], "resolve": run["resolve"], "at": case["points"]})) {
                Ok(r) => json!({"case": case["name"], "step": step, "method": "IGA", "spacing": run["spacing"], "resolve": run["resolve"], "unknowns": r["unknowns"],
                    "energy": r["strain_energy"], "umax": r["max_displacement"]["value"], "vmax": r["max_von_mises"]["value"], "points": r["points"], "seconds": t.elapsed().as_secs_f64(), "warnings": r["warnings"]}),
                Err(e) => json!({"case": case["name"], "step": step, "method": "IGA", "spacing": run["spacing"], "resolve": run["resolve"], "refused": e.to_string()}),
            };
            println!("{row}");
        }
    }
    Ok(())
}
