//! Explicit review workflow. A new directory per revision prevents stale reuse.
use super::*;
use solidcraft_trivariate::json::Json;
use std::{
    env, fs,
    io::Write,
    path::Path,
    process::{Command, Stdio},
};

fn run(cmd: &mut Command, input: &str) -> Result<String> {
    let mut child = cmd.stdin(Stdio::piped()).stdout(Stdio::piped()).spawn()?;
    child
        .stdin
        .take()
        .ok_or("command has no stdin")?
        .write_all(input.as_bytes())?;
    let out = child.wait_with_output()?;
    if !out.status.success() {
        return Err(format!(
            "{} failed: {}",
            cmd.get_program().to_string_lossy(),
            String::from_utf8_lossy(&out.stdout)
        )
        .into());
    }
    Ok(String::from_utf8(out.stdout)?)
}

fn snapshot(input: &Path, out: &Path) -> Result<()> {
    let data = run(
        Command::new("solidcraft-cli")
            .args(["run", "-", "--in"])
            .arg(input)
            .arg("--out")
            .arg(out.join("host.step"))
            .arg("--results"),
        r#"[{"command":"timeline.export_script","params":{}}]"#,
    )?;
    let export = parse(&data)?;
    let [one] = export.items()? else {
        return Err("ambiguous timeline export".into());
    };
    if !one.field("omitted")?.items()?.is_empty() {
        return Err("incomplete export".into());
    }
    fs::write(out.join("timeline.json"), one.to_string())?;
    run(
        Command::new(env::var_os("SCT_WIDE_COLUMNS").ok_or("set SCT_WIDE_COLUMNS")?)
            .arg(out.join("timeline.json"))
            .arg(out.join("native"))
            .arg("--placed"),
        "",
    )?;
    if !fs::read_to_string(out.join("native.contacts.txt"))?
        .trim()
        .is_empty()
    {
        return Err("displaced geometry needs a separate host comparison".into());
    }
    // This review command requires the independent external STEP oracle.
    // Refuse to solve on missing evidence or a failed comparison.
    let audit = run(
        Command::new(env::var_os("SCT_FREECAD_PYTHON").ok_or("set SCT_FREECAD_PYTHON")?)
            .arg("-c")
            .arg(include_str!("../tests/check_step.py"))
            .arg(out.join("host.step"))
            .arg(out.join("native.step")),
        "",
    )?;
    if audit.lines().last() != Some("host comparison passed") {
        return Err("missing host evidence".into());
    }
    fs::write(out.join("host-check.txt"), audit)?;
    Ok(())
}

fn show(out: &Path) -> Result<()> {
    let quoted = |p: &str| -> Result<_> {
        Ok(Json::String(out.join(p).to_str().ok_or("invalid path")?.to_owned()).to_string())
    };
    let display = format!(
        r#"[{{"command":"results.import.vtu","params":{{"path":{},"unit":"mm"}}}},
        {{"command":"results.external.view","params":{{"association":"point","field":"u","component":"magnitude","displacement":"u","scale":1,"show":true}}}}"#,
        quoted("result.vtu")?
    );
    fs::write(out.join("view.json"), format!("{display}]"))?;
    run(
        Command::new("fieldcraft-cli")
            .arg("snapshot")
            .arg(out.join("view.json"))
            .arg("--out")
            .arg(out.join("view.png")),
        "",
    )?;
    let save = format!(
        r#"{display},{{"command":"file.save_as","params":{{"path":{},"results":true}}}}]"#,
        quoted("result.fieldcraft")?
    );
    fs::write(out.join("save.json"), save)?;
    let log = run(
        Command::new("fieldcraft-cli")
            .arg("run")
            .arg(out.join("save.json"))
            .arg("--results"),
        "",
    )?;
    fs::write(out.join("display.log"), log)?;
    if !out.join("result.fieldcraft").is_file() {
        return Err("missing FieldCraft result".into());
    }
    Ok(())
}

pub fn study(args: Vec<String>, open: bool) -> Result<()> {
    let [input, out, fixed, loaded, pressure, h] = args.as_slice() else {
        return Err("expected design.sc fresh-directory clamp-id pressure-id MPa spacing".into());
    };
    let h: f64 = h.parse()?;
    if !h.is_finite() || h <= 0. {
        return Err("invalid spacing".into());
    }
    let req = faces::Request {
        fixed: fixed.clone(),
        loaded: loaded.clone(),
        pressure: pressure.parse()?,
    };
    let input = fs::canonicalize(input)?;
    fs::create_dir(out)?;
    let out = fs::canonicalize(out)?;
    let revision = fs::read(&input)?;
    snapshot(&input, &out)?;
    let body =
        WideNurbsBody::from_json(&parse(&fs::read_to_string(out.join("native.body.json"))?)?)?;
    let selections = req.resolve(&body)?;
    let field = solve::loaded(&body, h, &BTreeSet::new(), Some(selections))?;
    view::export(
        &field,
        out.join("result.vtu").to_str().ok_or("invalid path")?,
    )?;
    if fs::read(&input)? != revision {
        return Err("design changed during study".into());
    }
    show(&out)?;
    if fs::read(&input)? != revision {
        return Err("design changed during display".into());
    }
    let summary=format!("fixed {fixed} loaded {loaded} pressure_MPa {pressure} spacing_mm {h} work_Nmm {} volume_mm3 {} residual {}",
        field.solution.work,field.solution.volume,field.solution.residual);
    fs::write(out.join("complete.txt"), &summary)?;
    println!("{summary}");
    if open {
        let status = Command::new("fieldcraft")
            .arg(out.join("result.fieldcraft"))
            .status()?;
        if !status.success() {
            return Err("FieldCraft desktop failed to open the saved result".into());
        }
    }
    Ok(())
}
