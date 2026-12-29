//! Trusted desktop companion for the isolated SolidCraft handoff command.
//! The guest has no process access. Only the launcher supplies executable paths.
use serde_json::{Value, json};
use std::{
    env, fs,
    io::Write,
    path::{Path, PathBuf},
    process::{Child, Command, Stdio},
    time::{Duration, SystemTime, UNIX_EPOCH},
};
type Result<T> = std::result::Result<T, Box<dyn std::error::Error>>;

fn script(snapshot: &Value) -> Result<Value> {
    let rows = snapshot["script"]["commands"]
        .as_array()
        .ok_or("Missing design history")?;
    if rows.is_empty()
        || snapshot["omitted"]
            .as_array()
            .is_none_or(|a| a.iter().any(|s| s != "the Home view"))
    {
        return Err("Missing or incomplete SolidCraft history".into());
    }
    let mut commands = Vec::new();
    for row in rows {
        let f = &row["params"]["feature"];
        let kind = f["type"].as_str().unwrap_or("unknown operation");
        if row["command"] != "timeline.add"
            || !matches!(
                kind,
                "box" | "sketch" | "cylinder" | "extrude" | "fillet" | "chamfer"
            )
        {
            return Err(format!("Unsupported feature {kind}. Use the supported design operations or open the original design in FieldCraft for standard FEM.").into());
        }
        commands.push(json!({"command":"timeline.add","params":{"feature":f}}));
    }
    Ok(json!({"commands":commands}))
}

fn replay(input: &Path, destination: &Path) -> Result<PathBuf> {
    let bytes = fs::read(input)?;
    let history = script(&serde_json::from_slice(&bytes)?)?;
    let name = SystemTime::now().duration_since(UNIX_EPOCH)?.as_nanos();
    let folder = destination.join(format!("study-{name}"));
    fs::create_dir(&folder)?;
    let design = folder.join("part.sc");
    let mut cli = Command::new("solidcraft-cli")
        .args(["run", "-", "--quiet", "--save"])
        .arg(&design)
        .stdin(Stdio::piped())
        .stderr(Stdio::piped())
        .spawn()?;
    let sent = cli
        .stdin
        .take()
        .ok_or("No script input")?
        .write_all(&serde_json::to_vec(&history)?);
    let output = cli.wait_with_output()?;
    sent?;
    if !output.status.success() || !design.is_file() {
        return Err(format!(
            "SolidCraft replay failed. {}",
            String::from_utf8_lossy(&output.stderr)
        )
        .into());
    }
    fs::write(folder.join("timeline.json"), bytes)?;
    Ok(design)
}

#[derive(Default)]
struct Studies {
    current: Option<Child>,
    previous: Vec<Child>,
}

impl Studies {
    fn reap(&mut self) -> Result<()> {
        self.previous
            .retain_mut(|p| matches!(p.try_wait(), Ok(None)));
        if let Some(window) = &mut self.current
            && window.try_wait()?.is_some()
        {
            // Never update a different, older study after closing the paired one.
            self.current = None;
        }
        Ok(())
    }

    fn send(&mut self, profile: &Path, app: &Path, input: &Path, new_study: bool) -> Result<()> {
        let design = replay(input, profile)?;
        self.reap()?;
        if !new_study && let Some(window) = &mut self.current {
            let folder = design
                .parent()
                .and_then(Path::file_name)
                .and_then(|v| v.to_str())
                .ok_or("Missing study directory")?;
            let pipe = window
                .stdin
                .as_mut()
                .ok_or("The paired window is unavailable")?;
            writeln!(pipe, "{folder}")?;
            println!("Sent {} to the paired study", design.display());
            return Ok(());
        }
        let child = Command::new(app)
            .arg("--solidcraft-session")
            .arg(&design)
            .stdin(Stdio::piped())
            .spawn()?;
        println!("Opening {}", design.display());
        if let Some(mut other) = self.current.replace(child) {
            drop(other.stdin.take());
            self.previous.push(other);
        }
        Ok(())
    }
}

fn updated(file: &Path) -> Option<SystemTime> {
    let meta = file.symlink_metadata().ok()?;
    meta.is_file().then(|| meta.modified().ok()).flatten()
}

fn main() -> Result<()> {
    let mut args = env::args_os().skip(1);
    let profile = PathBuf::from(args.next().ok_or("Expected profile directory")?).canonicalize()?;
    let app = PathBuf::from(args.next().ok_or("Expected FieldCraft executable")?).canonicalize()?;
    let folder = profile.join("companion");
    let inputs = [
        folder.join("timeline.json"),
        folder.join("new.timeline.json"),
    ];
    let mut cmd = Command::new("solidcraft");
    cmd.env("XDG_DATA_HOME", profile.join("donnees"))
        .env("SOLIDCRAFT_SETTINGS_DIR", profile.join("reglages"))
        .args(["--new-instance", "--view", "model"]);
    if let Some(path) = args.next() {
        cmd.arg(PathBuf::from(path).canonicalize()?);
    }
    if let Ok(port) = env::var("SOLIDCRAFT_HANDOFF_TEST_PORT") {
        cmd.arg("--control").arg(port.parse::<u16>()?.to_string());
    }
    let lock = fs::File::create(profile.join("handoff.lock"))?;
    lock.try_lock()
        .map_err(|_| "This profile is already running")?;
    // Never replay stale requests after a restart.
    let mut seen = inputs.each_ref().map(|p| updated(p));
    let mut sc = cmd.spawn()?;
    let mut studies = Studies::default();
    loop {
        std::thread::sleep(Duration::from_millis(300));
        studies.reap()?;
        let mut pending = inputs
            .iter()
            .enumerate()
            .filter_map(|(i, f)| {
                let time = updated(f)?;
                (Some(time) != seen[i]).then_some((time, i))
            })
            .collect::<Vec<_>>();
        pending.sort_unstable();
        for (time, i) in pending {
            let input = &inputs[i];
            std::thread::sleep(Duration::from_millis(100));
            if updated(input) != Some(time) {
                continue;
            }
            seen[i] = Some(time);
            if let Err(e) = studies.send(&profile, &app, input, i == 1) {
                eprintln!("{e}");
                let _ = Command::new("kdialog")
                    .arg("--error")
                    .arg(e.to_string())
                    .status();
            }
        }
        if sc.try_wait()?.is_some() {
            break;
        }
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn only_replays_feature_records() {
        let mut v = json!({"omitted":[],"script":{"commands":[{"command":"timeline.add","params":{"feature":{"type":"box"},"ignored":true}}]}});
        assert!(
            script(&v).unwrap()["commands"][0]["params"]
                .get("ignored")
                .is_none()
        );
        v["omitted"] = json!(["feature"]);
        assert!(script(&v).is_err());
        v["omitted"] = json!([]);
        v["script"]["commands"][0]["params"]["feature"]["type"] = json!("import");
        assert!(script(&v).is_err());
        v["script"]["commands"][0]["params"]["feature"]["type"] = json!("box");
        v["script"]["commands"][0]["command"] = json!("file.open");
        assert!(script(&v).is_err());
    }
    #[test]
    fn finishing_operations_are_never_dropped() {
        for kind in ["fillet", "chamfer"] {
            for i in 1..=50 {
                let mut feature = json!({"type":kind,"name":"Finish","body":"Bracket",
                    "edge_names":["base|end"], "edges":[[i,-i,i*3]]});
                let key = if kind == "fillet" {
                    "radius"
                } else {
                    "distance"
                };
                feature[key] = json!(format!("{} mm", i as f64 / 17.));
                let commands = json!([{"command":"timeline.add","params":{"feature":{"type":"box"}}},
                    {"command":"timeline.add","params":{"feature":feature}}]);
                let v = json!({"omitted":[],"script":{"commands":commands}});
                assert_eq!(script(&v).unwrap(), v["script"]);
            }
        }
    }

    #[test]
    fn replay_preserves_generated_features() {
        let mut seed = 20261227u64;
        let mut draw = || {
            seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1);
            (seed >> 48) as f64 / 65536.
        };
        for i in 0..50 {
            let scale = 2f64.powi(i % 11 - 5);
            let mut size = [0.; 3].map(|_| scale * (1. + draw()));
            size.rotate_left((i % 3) as usize);
            let origin = [0.; 3].map(|_| (draw() - 0.5) * 1024.);
            let f = json!({"type":"box","id":i+1,"name":format!("Part{i}"),
                "operation":"new_body", "corner":origin,
                "length":size[0].to_string(),"width":size[1].to_string(),
                "height":size[2].to_string()});
            let cmd = json!({"command":"timeline.add","params":{"feature":f}});
            let v = json!({"omitted":["the Home view"],"script":{"commands":[cmd]}});
            assert_eq!(script(&v).unwrap(), v["script"]);
        }
    }
}
