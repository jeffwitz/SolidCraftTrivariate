//! Offline engineering test of the public Rust station editor and immutable
//! revision references, not a host session and not a production adapter.
use solidcraft_trivariate::{
    json::{parse, Json},
    section_patches::{verified_revision, FeatureReference, NativeFeature},
};
use std::{fs, path::Path};

fn at<'a>(v: &'a mut Json, key: &str) -> &'a mut Json {
    let Json::Object(map) = v else {
        panic!("object expected")
    };
    map.get_mut(key).unwrap()
}
fn change_length(j: &Json, n: i64) -> Json {
    let mut d = j.clone();
    *at(at(&mut d, "law"), "length") = Json::Number(n.to_string());
    d
}
fn check_sources(f: &NativeFeature, g: &NativeFeature) {
    let (a, b) = (f.body(), g.body());
    assert_eq!(f.uuid(), g.uuid());
    assert_eq!(a.boundary_regions, b.boundary_regions);
    assert_eq!(a.interfaces, b.interfaces);
    assert_eq!(a.embedded_edges, b.embedded_edges);
    assert_eq!(a.parents.len(), b.parents.len());
    for (p, q) in a.parents.iter().zip(&b.parents) {
        assert_eq!(
            (&p.id, p.shape, p.degrees, &p.knots),
            (&q.id, q.shape, q.degrees, &q.knots)
        );
        assert_ne!(p.controls, q.controls);
    }
}
fn refusals(f: &mut NativeFeature, design: &Json) {
    let old = f.revision();
    let mut bad = design.clone();
    *at(at(at(&mut bad, "law"), "section"), "base_operation_id") =
        Json::String("unrelated-operation".to_owned());
    for next in [bad, change_length(design, 0), change_length(design, -1)] {
        assert!(f.edit_station(next).is_err());
        assert_eq!(old, f.revision());
    }
}
fn run(dir: &Path, out: &Path) {
    let text = fs::read_to_string(dir.join("feature.json")).unwrap();
    let saved = parse(&text).unwrap();
    let source = NativeFeature::from_json(&saved).unwrap();
    let original = source.revision();
    assert_eq!(text, original.0);
    let before = FeatureReference {
        uuid: source.uuid().to_owned(),
        revision: original.1.clone(),
        host_feature: None,
    };
    let design = parse(&fs::read_to_string(dir.join("definition.json")).unwrap()).unwrap();
    let Json::Number(length) = design.field("law").unwrap().field("length").unwrap() else {
        panic!("numeric length")
    };
    let (n, fraction) = length.split_once('.').unwrap_or((length, ""));
    assert!(fraction.chars().all(|d| d == '0'));
    let request = change_length(&design, n.parse::<i64>().unwrap() + 1);
    let mut f = verified_revision(&text, &before).unwrap();
    refusals(&mut f, &design);
    if let Err(e) = f.edit_station(request.clone()) {
        assert_eq!(original, f.revision());
        println!("{}\tunchanged\t{}", dir.display(), e);
        fs::write(out.join("refusal"), e).unwrap();
        fs::write(out.join("request.json"), request.to_string()).unwrap();
        return;
    }
    let next = f.revision();
    assert_ne!(original.1, next.1);
    let mut expected = request.clone();
    let saved = f.to_json();
    let stored = saved.field("section").unwrap().field("base").unwrap();
    if stored.field("retained_axial_spans").is_ok() {
        let Json::Object(map) = &mut expected else {
            unreachable!()
        };
        let spans = source.body().parents[0].shape[2] - 1;
        map.insert(
            "retained_axial_spans".into(),
            Json::Number(spans.to_string()),
        );
    }
    assert_eq!(stored, &expected);
    assert_eq!(f.definition_body().unwrap(), *f.body());
    check_sources(&source, &f);
    let after = FeatureReference {
        uuid: before.uuid.clone(),
        revision: next.1.clone(),
        host_feature: None,
    };
    assert!(verified_revision(&next.0, &before).is_err());
    assert!(verified_revision(&text, &after).is_err());
    fs::write(out.join("native.json"), &next.0).unwrap();
    let bytes = fs::read_to_string(out.join("native.json")).unwrap();
    let mut reloaded = verified_revision(&bytes, &after).unwrap();
    assert_eq!(next, reloaded.revision());
    fs::write(
        out.join("native.step"),
        reloaded.export_feature_step().unwrap(),
    )
    .unwrap();
    refusals(&mut reloaded, &request);
    reloaded.edit_station(design.clone()).unwrap();
    assert_eq!(original, reloaded.revision());
    reloaded.edit_station(request).unwrap();
    assert_eq!(next, reloaded.revision());
    assert_eq!(text, fs::read_to_string(dir.join("feature.json")).unwrap());
    println!("{}\tedited\t{}\t{}", dir.display(), original.1, next.1);
}
fn main() {
    let args: Vec<_> = std::env::args_os().collect();
    let root = Path::new(&args[1]);
    let out = Path::new(&args[2]);
    fs::create_dir(out).unwrap();
    let mut dirs = fs::read_dir(root)
        .unwrap()
        .map(|x| x.unwrap().path())
        .filter(|p| p.join("body.step").exists())
        .collect::<Vec<_>>();
    dirs.sort();
    assert_eq!(dirs.len(), 10);
    for d in dirs {
        let target = out.join(d.file_name().unwrap());
        fs::create_dir(&target).unwrap();
        run(&d, &target);
    }
}
