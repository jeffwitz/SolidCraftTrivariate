//! Solve one benchmark case with the native volume IGA of FieldCraft and export its STEP file.
//! Use the temporary build from build_tools.py. Optional .fc files contain the model and its source.
use fieldcraft_engine::Session;
use serde_json::{Value, json};
use std::time::Instant;

use std::io::Write;
use std::path::Path;

type Error = Box<dyn std::error::Error>;

fn open(source: &Path, case: &Value) -> Result<Session, Error> {
    let mut s = Session::default();
    match source.extension().and_then(|v| v.to_str()) {
        Some("sc") => {
            s.execute("geometry.open", &json!({"path":source}))?;
        }
        Some("fc") => {
            s.execute("file.open", &json!({"path":source}))?;
        }
        Some("json") => {
            let history: Value = serde_json::from_slice(&std::fs::read(source)?)?;
            let design = fieldcraft_geometry::script_design(&history["script"].to_string())?;
            let path = std::env::temp_dir().join(format!("fc-reference-{}.sc", std::process::id()));
            let mut file = std::fs::File::create_new(&path)?;
            let done = file.write_all(&design).map_err(Error::from).and_then(|()| {
                s.execute("geometry.open", &json!({"path":path}))
                    .map_err(Error::from)
            });
            std::fs::remove_file(path)?;
            done?;
        }
        _ => return Err("expected .sc, .fc or exported history".into()),
    }
    if source.extension().is_none_or(|e| e != "fc") {
        define(&mut s, case)?;
    }
    Ok(s)
}

fn define(s: &mut Session, case: &Value) -> Result<(), Error> {
    let [one] = s.design.as_deref().ok_or("no design")?.bodies.as_slice() else {
        return Err("expected exactly one solid".into());
    };
    let body = one.name.clone();
    let faces = |f: &Value| -> Vec<Value> {
        f.as_array()
            .into_iter()
            .flatten()
            .map(|x| json!({"body": body, "face": x}))
            .collect()
    };
    let mut script = vec![
        json!({"command": "model.set.create", "params": {"name": "PART", "geometry": [{"body": body}]}}),
        json!({"command": "model.material.create", "params": {"name": "M", "elastic": {"type": "isotropic", "young": case["young"], "poisson": case["poisson"]}}}),
        json!({"command": "model.section.create", "params": {"name": "Solid", "set": "PART", "material": "M", "kind": {"type": "solid"}}}),
    ];
    // sets: {name: [faces]}
    for (name, f) in case["sets"].as_object().ok_or("sets")? {
        script.push(
            json!({"command": "model.set.create", "params": {"name": name, "geometry": faces(f)}}),
        );
    }
    for step in case["steps"].as_array().ok_or("steps")? {
        let name = step["name"].as_str().ok_or("step name")?;
        let (mut bcs, mut loads) = (vec![], vec![]);
        for (i, b) in step["supports"]
            .as_array()
            .ok_or("supports")?
            .iter()
            .enumerate()
        {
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
    }
    s.run_script(&json!(script))?;
    Ok(())
}

fn prepare(s: &mut Session, case: &Value, path: &Path) -> Result<(), Error> {
    if path.exists() {
        return Err("refusing to overwrite study".into());
    }
    let uniform = case["iga"]
        .as_array()
        .ok_or("no study settings")?
        .iter()
        .filter(|r| r["resolve"] == "native_uniform")
        .min_by(|a, b| {
            a["spacing"]
                .as_f64()
                .partial_cmp(&b["spacing"].as_f64())
                .unwrap()
        })
        .ok_or("no uniform setting")?;
    for step in case["steps"].as_array().ok_or("steps")? {
        s.execute(
            "mesh.iga",
            &json!({"step":step["name"],"spacing":uniform["spacing"],"resolve":uniform["resolve"]}),
        )?;
    }
    s.execute(
        "file.save_as",
        &json!({"path":path,"geometry":"embed","results":false}),
    )?;
    *s = open(path, case)?;
    Ok(())
}

fn main() -> Result<(), Error> {
    let mut a: Vec<_> = std::env::args().skip(1).collect();
    if let [option, from, drawing, to] = a.as_slice() {
        if option == "--update" {
            if Path::new(to).exists()
                || Path::new(from).extension().is_none_or(|s| s != "fc")
                || Path::new(drawing).extension().is_none_or(|s| s != "sc")
                || Path::new(to).extension().is_none_or(|s| s != "fc")
            {
                return Err("expected --update EXISTING.fc REVISED.sc NEW.fc".into());
            }
            let mut s = open(Path::new(from), &Value::Null)?;
            let info = s.execute("geometry.open", &json!({"path":drawing,"model":"keep"}))?;
            s.execute(
                "file.save_as",
                &json!({"path":to,"geometry":"embed","results":false}),
            )?;
            println!("{info}");
            return Ok(());
        }
    }
    if let [option, path] = a.as_slice() {
        if option == "--study" && Path::new(path).extension().is_some_and(|s| s == "fc") {
            // Dispatch exactly as Solve does. No overrides from the external test case.
            let mut s = open(Path::new(path), &Value::Null)?;
            println!("{}", s.execute("solve.run", &json!({}))?);
            return Ok(());
        }
    }
    let setup = a.last().is_some_and(|x| x == "--design-only");
    if setup {
        a.pop();
    }
    if !(3..=4).contains(&a.len()) || Path::new(&a[2]).exists() {
        return Err(
            "expected CASE.json DRAWING.sc|STUDY.fc|HISTORY.json NEW.step [NEW.fc] [--design-only]"
                .into(),
        );
    }
    let case: Value = serde_json::from_slice(&std::fs::read(&a[0])?)?;
    let mut s = open(Path::new(&a[1]), &case)?;
    if let Some(path) = a.get(3) {
        prepare(&mut s, &case, Path::new(path))?;
    }
    let [one] = s.design.as_deref().ok_or("no design")?.bodies.as_slice() else {
        return Err("expected one body".into());
    };
    let volume = one.measure()?.volume;
    s.execute("geometry.export.step", &json!({"path":a[2]}))?;
    println!("{}", json!({"case":case["name"],"volume":volume}));
    if setup {
        return Ok(());
    }
    for step in case["steps"].as_array().ok_or("steps")? {
        let step = step["name"].as_str().ok_or("step name")?;
        for run in case["iga"].as_array().ok_or("iga")? {
            let t = Instant::now();
            let row = match s.execute("solve.static.iga", &json!({"step": step, "spacing": run["spacing"], "resolve": run["resolve"], "at": case["points"]})) {
                Ok(r) => json!({"case": case["name"], "step": step, "method": "IGA", "spacing": run["spacing"], "resolve": run["resolve"], "unknowns": r["unknowns"],
                    "energy": r["strain_energy"], "umax": r["max_displacement"]["value"], "vmax": r["max_von_mises"]["value"],
                    "volume":r["volume"], "parents":r["volumes"], "spans":r["knot_spans"], "degree_range":r["degree_range"],
                    "gauss_order_range":r["gauss_order_range"], "solver":r["volume_solver"],
                    "vertices":r["singular_span_vertices"], "force":r["applied_total"], "reaction":r["reaction_total"], "points": r["points"], "seconds": t.elapsed().as_secs_f64(), "warnings": r["warnings"]}),
                Err(e) => json!({"case": case["name"], "step": step, "method": "IGA", "spacing": run["spacing"], "resolve": run["resolve"], "refused": e.to_string()}),
            };
            println!("{row}");
        }
    }
    Ok(())
}
