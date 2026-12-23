#[path = "references/stations/mod.rs"]
mod data;
#[path = "references/station_rows.rs"]
mod rows;
use data::{oracle::*, *};
use solidcraft_trivariate::{
    json::{parse, Json},
    section_patches::{verified_revision, FeatureReference, NativeFeature},
};
use std::{
    io::{Read, Write},
    process::{Command, Stdio},
    time::Instant,
};

fn recipe(law: &str) -> Json {
    parse(&format!(
        r#"{{"schema":"station_solid_v1","frame":null,"law":{{{law}}}}}"#
    ))
    .unwrap()
}
fn line(j: &Json, d: i64) -> Json {
    recipe(&format!(r#""kind":"extrusion","section":{j},"length":{d}"#))
}
fn turn(p: &Profile, r: i64) -> Json {
    recipe(&format!(
        r#""kind":"revolution","section":{},"axis":1,"offset":{},"quarters":{}"#,
        p.recipe(),
        -r,
        p.quarters
    ))
}
fn blend(sections: &[(i64, Json)], delta: i64) -> Json {
    let levels = sections
        .iter()
        .enumerate()
        .map(|(i, (h, j))| {
            format!(
                r#"{{"section":{j},"height":{},"shift":0}}"#,
                h + if i == 0 { 0 } else { delta }
            )
        })
        .collect::<Vec<_>>()
        .join(",");
    recipe(&format!(r#""kind":"loft","levels":[{levels}]"#))
}
fn path(p: &Profile, c: &[Elbow], delta: i64) -> Json {
    let mut steps = vec![];
    for (i, &(l, r, quarters, d)) in c.iter().enumerate() {
        assert_eq!(quarters, 1);
        let mut v = [0; 2];
        v[d.unsigned_abs() as usize - 1] = d.signum();
        let r = r + if i == 0 { delta } else { 0 };
        steps.push(format!(r#"{{"kind":"line","length":{l}}},{{"kind":"arc","normal":{v:?},"radius":{r},"half_tan":1}}"#));
    }
    steps.push(format!(r#"{{"kind":"line","length":{}}}"#, p.height));
    recipe(&format!(
        r#""kind":"sweep","section":{},"steps":[{}],"closed":false"#,
        p.recipe(),
        steps.join(",")
    ))
}
fn reopen(feature: &NativeFeature) -> Result<NativeFeature, String> {
    let (text, revision) = feature.revision();
    let other = verified_revision(
        &text,
        &FeatureReference {
            uuid: feature.uuid().to_owned(),
            revision,
            host_feature: None,
        },
    )?;
    if other.body() != feature.body() || other.revision().0 != text {
        return Err("reopen changed payload".into());
    }
    Ok(other)
}
fn edited(f: &NativeFeature, j: Json) -> Result<(), String> {
    let mut next = reopen(f)?;
    match next.edit_station(j) {
        Err(_) if next.revision() == f.revision() => Ok(()),
        Err(_) => Err("non-atomic rejection".into()),
        Ok(()) => {
            let a = f.body();
            let b = next.body();
            if a == b
                || a.interfaces != b.interfaces
                || a.boundary_regions != b.boundary_regions
                || a.parents.len() != b.parents.len()
                || a.parents
                    .iter()
                    .zip(&b.parents)
                    .any(|(x, y)| (x.shape, x.degrees, &x.knots) != (y.shape, y.degrees, &y.knots))
            {
                return Err("unpreserved edit".into());
            }
            reopen(&next)?;
            Ok(())
        }
    }
}

// The frozen reader uses a PID-based temporary STEP. Give each readback a
// private PID even when the draw dispatches independent cases concurrently.
#[test]
#[ignore = "OCCT subprocess only"]
fn occt_worker() {
    let mut step = String::new();
    std::io::stdin().read_to_string(&mut step).unwrap();
    eprintln!("RESULT {:?}", readback(&step));
}
fn occt(step: &str) -> Result<[f64; 4], String> {
    let run = || -> std::io::Result<_> {
        let mut child = Command::new(std::env::current_exe()?)
            .args(["--ignored", "--exact", "occt_worker", "--nocapture"])
            .stdin(Stdio::piped())
            .stderr(Stdio::piped())
            .stdout(Stdio::null())
            .spawn()?;
        child.stdin.take().unwrap().write_all(step.as_bytes())?;
        child.wait_with_output()
    };
    let output = run().map_err(|e| e.to_string())?;
    let log = String::from_utf8_lossy(&output.stderr);
    let row = log
        .lines()
        .find_map(|s| s.strip_prefix("RESULT "))
        .ok_or("missing OCCT result")?;
    if !output.status.success() {
        return Err("OCCT worker failed".into());
    }
    let a = row
        .strip_prefix("Ok(")
        .and_then(|s| s.strip_suffix(')'))
        .ok_or_else(|| row.to_owned())?;
    let v = parse(a)?;
    v.items()?
        .iter()
        .map(Json::number)
        .collect::<Result<Vec<_>, _>>()?
        .try_into()
        .map_err(|_| "missing moments".into())
}
struct Case {
    name: &'static str,
    design: Json,
    edit: Json,
    volume: f64,
}
fn inputs(seed: u64) -> Vec<Case> {
    let mut v = vec![];
    for p in profiles(seed).iter().take(20) {
        v.push(Case {
            name: "extrusion",
            design: line(&p.recipe(), p.height),
            edit: line(&p.recipe(), p.height + 1),
            volume: p.area() * p.height as f64,
        });
        v.push(Case {
            name: "revolution",
            design: turn(p, p.offset),
            edit: turn(p, p.offset + 1),
            volume: revolution(p),
        });
    }
    for a in lofts(seed, false).iter().take(20) {
        v.push(Case {
            name: "loft",
            design: blend(&a.sections, 0),
            edit: blend(&a.sections, 1),
            volume: a.volume,
        });
    }
    for (p, c) in paths(seed, true).iter().take(20) {
        v.push(Case {
            name: "sweep",
            design: path(p, c, 0),
            edit: path(p, c, 1),
            volume: guldin(p, c),
        });
    }
    v
}
fn verify(case: &Case, us: &mut u128) -> Result<(usize, usize, usize), String> {
    let start = Instant::now();
    let built = NativeFeature::compile_station("design".into(), case.design.clone());
    *us = start.elapsed().as_micros();
    let f = built?;
    let stat = f.body().validate_structure()?;
    edited(&f, case.edit.clone())?;
    let m = integrate(f.body(), None)?;
    if !close(m[0], case.volume) {
        return Err("ideal volume".into());
    }
    let step = f.export_feature_step()?;
    let measures = occt(&step)?;
    if !compare(measures, m) {
        return Err(format!("OCCT disagreement: {measures:?} vs {m:?}"));
    }
    Ok((stat.parents, stat.spans, stat.controls))
}
#[test]
#[ignore = "single frozen draw or development"]
fn cohort() {
    let cases = inputs(rows::seed().unwrap_or(78));
    rows::cases(&cases, |i, c| {
        let mut us = 0;
        let r = verify(c, &mut us);
        (
            format!("{}/{}", c.name, if i < 40 { i / 2 } else { i % 20 }),
            us,
            r,
        )
    });
}
fn build(j: Json) -> NativeFeature {
    NativeFeature::compile_station("part".into(), j).unwrap()
}
#[test]
fn generated_replay() {
    for p in profiles(340) {
        let f = build(line(&p.recipe(), p.height));
        assert!(f.regular_analysis_parents().is_err());
        assert_eq!(
            f.station_report()
                .unwrap()
                .field("analysis")
                .unwrap()
                .text(),
            Ok("deferred")
        );
        reopen(&f).unwrap();
    }
}
#[test]
fn refusals_are_atomic() {
    let p = &profiles(13)[0];
    let design = line(&p.recipe(), p.height);
    let mut f = build(design.clone());
    let old = f.revision();
    for bad in [
        turn(p, p.offset),
        line(&p.recipe(), 0),
        line(&profiles(13)[1].recipe(), p.height),
        line(&p.recipe(), 5000),
    ] {
        assert!(f.edit_station(bad).is_err());
        assert_eq!(f.revision(), old);
    }
    let mut corrupted = f.to_json();
    fields(&mut corrupted).insert("context".into(), Json::String("old".into()));
    assert!(NativeFeature::from_json(&corrupted).is_err());
    let mut value = f.to_json();
    let mut other = design;
    fields(&mut other).insert(
        "frame".into(),
        parse(r#"{"origin":[5,2,1],"axes":[[0,1,0],[0,0,1],[1,0,0]]}"#).unwrap(),
    );
    f.edit_station(other).unwrap();
    assert_ne!(old, f.revision());
    for k in ["body", "body_digest"] {
        fields(&mut value).insert(k.into(), f.to_json().field(k).unwrap().clone());
    }
    assert!(NativeFeature::from_json(&value).is_err());
    let mut value = f.to_json();
    let r = fields(&mut value).get_mut("section").unwrap();
    fields(r).insert("replay".into(), Json::Null);
    assert!(NativeFeature::from_json(&value).is_err());
}
#[test]
fn frame_scale_and_ancestry() {
    let mut baseline = vec![];
    for scale in [1, 3] {
        let p = Profile {
            a: 5 * scale,
            b: 4 * scale,
            hole: scale,
            round: false,
            height: 10 * scale,
            offset: 12 * scale,
            quarters: 2,
        };
        let s = p.recipe();
        let polyline = recipe(&format!(
            r#""kind":"polyline","section":{s},"points":[[0,0,0],[0,0,{}],[{},0,{}]],"radii":[{}]"#,
            30 * scale,
            45 * scale,
            30 * scale,
            15 * scale
        ));
        reopen(&build(polyline)).unwrap();
        let levels = [
            (0, s.clone()),
            (p.height, s.clone()),
            (2 * p.height, s.clone()),
        ];
        for (i, mut j) in [
            line(&s, p.height),
            turn(&p, p.offset),
            blend(&levels, 0),
            path(&p, &[(p.height, 15 * scale, 1, 1)], 0),
        ]
        .into_iter()
        .enumerate()
        {
            if scale > 1 {
                fields(&mut j).insert(
                    "frame".into(),
                    parse(r#"{"origin":[5,2,1],"axes":[[0,1,0],[0,0,1],[1,0,0]]}"#).unwrap(),
                );
            }
            let f = build(j);
            let b = f.body();
            let mut ids = std::collections::BTreeSet::new();
            for w in &b.boundary_regions {
                if w.region.axis != 2 {
                    assert!(w.lineage.field("source").is_ok());
                    ids.insert(
                        w.lineage
                            .field("segment")
                            .unwrap()
                            .number::<usize>()
                            .unwrap(),
                    );
                }
            }
            assert_eq!(ids.len(), [1, 2, 2, 3][i]);
            let m = integrate(b, None).unwrap();
            if scale == 1 {
                let [v, x, y, z] = m;
                baseline.push([27. * v, 3. * z + 5., 3. * x + 2., 3. * y + 1.]);
            } else {
                assert!(compare(m, baseline[i]));
            }
            assert!(reopen(&f)
                .unwrap()
                .export_feature_step()
                .unwrap()
                .contains("ADVANCED_FACE"));
        }
    }
}
#[test]
fn accepted_dimension_and_retained_topology() {
    let section = sketch(&rect("stock", 0, 0, 5, 5, None), &[], 8);
    let mut f = build(line(&section, 8));
    f.edit_station(line(&section, 9)).unwrap();
    assert!(close(integrate(f.body(), None).unwrap()[0], 900.));
    let changed = sketch(&rect("stock", 0, 0, 6, 5, None), &[], 8);
    f.edit_station(line(&changed, 9)).unwrap();
    assert!(close(integrate(f.body(), None).unwrap()[0], 1080.));
    let arc = |t: &str, r: i64| {
        recipe(&format!(
            r#""kind":"sweep","section":{section},"steps":[{{"kind":"arc","normal":[1,0],"radius":{r},"half_tan":{t}}}],"closed":false"#
        ))
    };
    let mut f = build(arc("[1,2]", 11));
    f.edit_station(arc("[2,5]", 11)).unwrap();
    f.edit_station(arc("[2,5]", 12)).unwrap();
    let old = f.revision();
    assert!(f.edit_station(arc("[2,5]", 5)).is_err());
    assert_eq!(old, f.revision());
    let mut f = build(blend(&named_lofts()[3], 0));
    f.edit_station(blend(&named_lofts()[3], 1)).unwrap();
    reopen(&f).unwrap();
}
#[test]
fn cli_atomic_and_replay() {
    let dir = std::env::temp_dir().join(format!("station-sidecar-{}", std::process::id()));
    std::fs::create_dir(&dir).unwrap();
    let run = |cmd: &str, path: &str, target: &str| {
        Command::new(env!("CARGO_BIN_EXE_solidcraft-trivariate"))
            .current_dir(&dir)
            .args([cmd, path, target])
            .output()
            .unwrap()
    };
    let s = line(&profiles(0)[0].recipe(), 10);
    let input = dir.join("input.json");
    std::fs::write(&input, s.to_string()).unwrap();
    let cmd = "compile-station-solid";
    let a = run(cmd, "input.json", "native.json");
    assert!(a.status.success(), "{a:?}");
    let bytes = std::fs::read_to_string(dir.join("native.json")).unwrap();
    let f = NativeFeature::from_json(&parse(&bytes).unwrap()).unwrap();
    assert_eq!(bytes, f.revision().0);
    assert!(run("audit-native-feature", "native.json", "checked.step")
        .status
        .success());
    assert!(run(cmd, "input.json", "direct.step").status.success());
    assert!(!run(cmd, "input.json", "input.json").status.success());
    assert_eq!(std::fs::read_to_string(&input).unwrap(), s.to_string());
    std::fs::write(&input, "{}").unwrap();
    assert!(!run(cmd, "input.json", "native.json").status.success());
    assert_eq!(
        std::fs::read_to_string(dir.join("native.json")).unwrap(),
        bytes
    );
    std::fs::remove_dir_all(dir).unwrap();
}

#[path = "regressions/retained_station.rs"]
mod retained;
