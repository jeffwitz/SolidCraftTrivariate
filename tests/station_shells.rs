//! New, prospective audit. No dependency on STATION_RESERVED_SHA or the old driver.
#[path = "references/stations/mod.rs"]
mod data;
#[path = "references/station_witnesses.rs"]
mod witnesses;
use data::{oracle::*, *};
use solidcraft_trivariate::{
    json::{parse, Json},
    section_patches::{verified_revision, FeatureReference, NativeFeature},
};
use std::{
    io::Write,
    path::Path,
    process::{Command, Stdio},
};
use witnesses::{Motion::*, Source};

struct Case {
    key: String,
    src: Source,
    design: Json,
    edit: Json,
}
fn case(key: String, src: Source, law: impl Fn(i64) -> String) -> Case {
    let design = |d| {
        parse(&format!(
            r#"{{"schema":"station_solid_v1","frame":null,"law":{{{}}}}}"#,
            law(d)
        ))
        .unwrap()
    };
    Case {
        key,
        src,
        design: design(0),
        edit: design(1),
    }
}
fn turn(key: String, j: &Json, r: i64, q: u16) -> Case {
    case(key, Source::new(j, j, Turn(r as f64, q)), |d| {
        format!(
            r#""kind":"revolution","axis":1,"offset":{},"quarters":{q},"section":{j}"#,
            -r - d
        )
    })
}
fn blend(key: String, s: &[(i64, Json)]) -> Case {
    let (a, b, h) = (&s[0].1, &s[1].1, s[1].0);
    assert_eq!(s[0].0, 0);
    case(key, Source::new(a, b, Blend(h as f64)), |d| {
        format!(
            r#""kind":"loft","levels":[{{"section":{a},"height":0,"shift":0}},{{"section":{b},"height":{},"shift":0}}]"#,
            h + d
        )
    })
}
fn path(key: String, p: Profile, c: Vec<Elbow>) -> Case {
    let j = p.recipe();
    let h = p.height;
    case(key, Source::new(&j, &j, Path(p, c.clone())), |delta| {
        let mut steps = vec![];
        for (i, &(l, r, quarters, d)) in c.iter().enumerate() {
            assert_eq!(quarters, 1);
            let mut v = [0; 2];
            v[d.unsigned_abs() as usize - 1] = d.signum();
            let r = if i == 0 { r + delta } else { r };
            steps.push(format!(r#"{{"kind":"line","length":{l}}},{{"kind":"arc","normal":{v:?},"radius":{r},"half_tan":1}}"#))
        }
        steps.push(format!(r#"{{"kind":"line","length":{h}}}"#));
        format!(
            r#""kind":"sweep","steps":[{}],"section":{j},"closed":false"#,
            steps.join(",")
        )
    })
}
fn inputs(seed: u64) -> Vec<Case> {
    let mut cases = vec![];
    for (i, p) in profiles(seed).into_iter().take(20).enumerate() {
        let j = p.recipe();
        cases.push(case(
            format!("extrusion/{i}"),
            Source::new(&j, &j, Straight(p.height as f64)),
            |d| {
                format!(
                    r#""kind":"extrusion","length":{},"section":{j}"#,
                    p.height + d
                )
            },
        ));
        cases.push(turn(format!("revolution/{i}"), &j, p.offset, p.quarters));
    }
    for (i, l) in lofts(seed, false).into_iter().take(20).enumerate() {
        cases.push(blend(format!("loft/{i}"), &l.sections))
    }
    for (i, (p, c)) in paths(seed, true).into_iter().take(20).enumerate() {
        cases.push(path(format!("sweep/{i}"), p, c))
    }
    for (i, s) in named_lofts().iter().enumerate() {
        cases.push(blend(format!("named/{i}"), s))
    }
    // Same asymmetric pair of openings with and without a closing seam.
    let s = sketch(
        &rect("stock", 0, 0, 12, 6, None),
        &[circle("a", [-6, 0], 2, 10), rect("b", 6, 0, 2, 3, Some(10))],
        10,
    );
    for q in [3, 4] {
        cases.push(turn(format!("double/{q}"), &s, 24, q))
    }
    cases
}
fn replay(f: &NativeFeature) -> Result<NativeFeature, String> {
    let (text, revision) = f.revision();
    let copy = verified_revision(
        &text,
        &FeatureReference {
            uuid: f.uuid().to_owned(),
            revision,
            host_feature: None,
        },
    )?;
    if f.body() != copy.body() || copy.revision().0 != text {
        return Err("replay divergence".into());
    }
    Ok(copy)
}
fn edit(f: &NativeFeature, input: &Json) -> Result<&'static str, String> {
    let mut g = replay(f)?;
    if g.edit_station(input.clone()).is_err() {
        if g.revision() != f.revision() {
            return Err("non-atomic refusal".into());
        }
        return Ok("refused");
    }
    let (a, b) = (f.body(), g.body());
    if a == b
        || a.interfaces != b.interfaces
        || a.boundary_regions != b.boundary_regions
        || a.parents.len() != b.parents.len()
        || a.parents.iter().zip(&b.parents).any(|(x, y)| {
            (&x.id, x.degrees, x.shape, &x.knots) != (&y.id, y.degrees, y.shape, &y.knots)
        })
    {
        return Err("edit changed topology or did nothing".into());
    }
    replay(&g)?;
    Ok("edited")
}
fn inspect(
    file: &Path,
    probes: &[([f64; 3], i32)],
    volumes: &[f64],
    m: [f64; 4],
) -> Result<Vec<f64>, String> {
    let run = || -> std::io::Result<_> {
        let mut child = Command::new(std::env::var_os("STATION_SHELL_READER").unwrap())
            .arg(file)
            .arg(volumes.len().to_string())
            .stdin(Stdio::piped())
            .stdout(Stdio::piped())
            .spawn()?;
        let mut pipe = child.stdin.take().unwrap();
        let input = probes
            .iter()
            .map(|([x, y, z], tag)| format!("{x} {y} {z} {tag}\n"))
            .collect::<String>();
        let _ = pipe.write_all(input.as_bytes());
        drop(pipe);
        child.wait_with_output()
    };
    let out = run().map_err(|e| e.to_string())?;
    if !out.status.success() {
        return Err(format!("STEP audit {}", out.status));
    }
    let row = String::from_utf8_lossy(&out.stdout)
        .split_whitespace()
        .map(str::parse::<f64>)
        .collect::<Result<Vec<_>, _>>()
        .map_err(|_| "reader output")?;
    if row.len() != volumes.len() + 5
        || row.last() != Some(&(probes.len() as f64))
        || !compare(row[..4].try_into().unwrap(), m)
    {
        return Err(format!("STEP moments or probe count: {row:?} vs {m:?}"));
    }
    let sorted = |v: &[f64]| {
        let mut v = v.to_vec();
        v.sort_by(f64::total_cmp);
        v
    };
    if sorted(&row[4..row.len() - 1])
        .iter()
        .zip(sorted(volumes))
        .any(|(&x, y)| !close(x, y))
    {
        return Err(format!("signed shell volumes: {row:?} vs {volumes:?}"));
    }
    Ok(row)
}
fn verify(c: &Case, out: &Path) -> Result<String, String> {
    let key = c.key.replace('/', "-");
    let write = |ext: &str, s: String| {
        std::fs::write(out.join(format!("{key}.{ext}")), s).map_err(|e| e.to_string())
    };
    write("recipe.json", c.design.to_string())?;
    let f = NativeFeature::compile_station("check".into(), c.design.clone())?;
    let state = edit(&f, &c.edit)?;
    let volumes = c.src.volumes();
    let probes = c.src.probes();
    let mut count = 0;
    for &(p, tag) in &probes {
        if c.src.contains(p) != (tag == 0) {
            return Err(format!("probe/source disagreement: {p:?} {tag}"));
        }
    }
    let nodes = std::cell::Cell::new(0_u64);
    let m = checked_moments(f.body(), false, |p| {
        nodes.set(nodes.get() + 1);
        c.src.contains(p)
    })?;
    let expected = volumes.iter().sum();
    if !close(m[0], expected) {
        return Err(format!("source volume: {} vs {expected}", m[0]));
    }
    write("step", f.export_feature_step()?)?;
    let read = inspect(&out.join(format!("{key}.step")), &probes, &volumes, m)?;
    write(
        "measures.txt",
        format!("native {m:?}\nexpected_shells {volumes:?}\nstep {read:?}\n"),
    )?;
    for (_, tag) in &probes {
        count += usize::from(*tag == 0)
    }
    Ok(format!(
        "{state}\t{}\t{}\t{count}\t{}\t{}\t{}\t{}",
        volumes.len(),
        nodes.get(),
        probes.len() - count,
        m[0],
        expected,
        read[0]
    ))
}
#[test]
fn development_probes_agree_with_inverse_motion() {
    for c in inputs(211) {
        for (p, tag) in c.src.probes() {
            assert_eq!(c.src.contains(p), tag == 0, "{} {p:?}", c.key)
        }
    }
}
#[test]
#[ignore = "requires OCCT; run the prospective protocol once only"]
fn shell_audit() {
    let held = std::env::var("SHELL_FREEZE").ok();
    if let Some(sha) = held.as_ref() {
        assert_eq!(sha.len(), 40);
        assert!(sha.bytes().all(|b| b.is_ascii_hexdigit()));
        let git = Command::new("git")
            .args(["rev-parse", "HEAD"])
            .output()
            .unwrap();
        assert!(git.status.success());
        assert_eq!(String::from_utf8_lossy(&git.stdout).trim(), sha);
    }
    let seed = held
        .as_ref()
        .map(|s| u64::from_str_radix(&s[..16], 16).unwrap())
        .unwrap_or(211);
    let dir = std::path::PathBuf::from(std::env::var_os("SHELL_ARTIFACTS").unwrap());
    std::fs::create_dir(&dir).unwrap();
    let cases = inputs(seed);
    assert_eq!(cases.len(), 92);
    let failures = std::sync::atomic::AtomicUsize::new(0);
    std::thread::scope(|t| {
        for part in 0..3 {
            let held = &held;
            let (cases, dir, failures) = (&cases, &dir, &failures);
            t.spawn(move || {
                for i in (part..cases.len()).step_by(3) {
                    if held.is_none()
                        && ![
                            0, 3, 4, 5, 6, 40, 41, 60, 61, 62, 80, 83, 84, 88, 89, 90, 91,
                        ]
                        .contains(&i)
                    {
                        continue;
                    }
                    let c = &cases[i];
                    match verify(c, dir) {
                        Ok(s) => eprintln!("AUDIT\t{i}\t{}\tok\t{s}", c.key),
                        Err(e) => {
                            eprintln!("AUDIT\t{i}\t{}\tfailed\t{e}", c.key);
                            failures.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
                        }
                    }
                }
            });
        }
    });
    assert_eq!(failures.into_inner(), 0);
}
