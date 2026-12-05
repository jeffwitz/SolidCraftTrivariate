//! Few-patch sections without triangulation over the generality corpus.

use solidcraft_trivariate::{json::Json, section_patches};

#[path = "references/edge_generality_corpus.rs"]
mod corpus;

const SEED: u64 = 0x6e0d_2026_1204;

fn report(recipe: &Json) -> String {
    match section_patches::plan(recipe) {
        Ok(plan) => {
            let cells: usize = plan.patches.iter().map(|p| p.patch.cells.len()).sum();
            let failed: Vec<String> = plan
                .patches
                .iter()
                .filter(|p| p.patch.status != section_patches::CertificateStatus::Valid)
                .map(|p| format!("f{}:{:?}:{:?}", p.face, p.patch.status, p.patch.reason))
                .collect();
            format!(
                "faces {} cuts {} patches {} cells {} uncertified {:?}",
                plan.faces,
                plan.cuts,
                plan.patches.len(),
                cells,
                failed
            )
        }
        Err(e) => format!("refused: {e}"),
    }
}

#[test]
#[ignore = "diagnostic"]
fn print_corpus_section_patches() {
    for case in 0..24 {
        let spec = corpus::spec(case, SEED);
        println!("{} {}", spec.id, report(&corpus::recipe(&spec)));
    }
}

/// Map every recipe coordinate by `(x, y) -> (a x - b y + tx, b x + a y + ty) * k`
/// with `(a, b)` a quarter-turn power, on integer vertices and homogeneous
/// NURBS controls alike.
fn moved(recipe: &Json, quarter: u8, k: i64, t: [i64; 2]) -> Json {
    let (a, b) = [(1, 0), (0, 1), (-1, 0), (0, -1)][quarter as usize % 4];
    let point = |x: i64, y: i64, w: i64| -> [i64; 3] {
        [
            k * (a * x - b * y + t[0] * w),
            k * (b * x + a * y + t[1] * w),
            w,
        ]
    };
    let number = |v: i64| Json::Number(v.to_string());
    fn walk(value: &Json, key: &str, f: &dyn Fn(&Json, &str) -> Option<Json>) -> Json {
        if let Some(mapped) = f(value, key) {
            return mapped;
        }
        match value {
            Json::Object(map) => Json::Object(
                map.iter()
                    .map(|(k, v)| (k.clone(), walk(v, k, f)))
                    .collect(),
            ),
            Json::Array(items) => Json::Array(items.iter().map(|v| walk(v, key, f)).collect()),
            other => other.clone(),
        }
    }
    let f = |value: &Json, key: &str| -> Option<Json> {
        let items = value.items().ok()?;
        match key {
            "vertices" => Some(Json::Array(
                items
                    .iter()
                    .map(|p| {
                        let c = p.items().unwrap();
                        let [x, y, _] = point(c[0].number().unwrap(), c[1].number().unwrap(), 1);
                        Json::Array(vec![number(x), number(y)])
                    })
                    .collect(),
            )),
            "controls" => Some(Json::Array(
                items
                    .iter()
                    .map(|p| {
                        let c = p.items().unwrap();
                        let w: i64 = c[2].number().unwrap();
                        let [x, y, w] = point(c[0].number().unwrap(), c[1].number().unwrap(), w);
                        Json::Array(vec![number(x), number(y), number(w)])
                    })
                    .collect(),
            )),
            _ => None,
        }
    };
    walk(recipe, "", &f)
}

fn summary(recipe: &Json) -> (usize, usize, bool) {
    let plan = section_patches::plan(recipe).expect("few-patch plan");
    let cells = plan.patches.iter().map(|p| p.patch.cells.len()).sum();
    (plan.patches.len(), cells, plan.certified())
}

/// Every corpus body is cut into few patches without triangulation and
/// every cell of every patch is certified. The bounds are upper limits that
/// a change must not exceed (the triangulated planner used up to 358 blocks).
#[test]
fn corpus_sections_have_few_certified_patches() {
    for case in 0..24 {
        let spec = corpus::spec(case, SEED);
        let (patches, cells, certified) = summary(&corpus::recipe(&spec));
        assert!(
            patches <= 12 && cells <= 80,
            "{}: {patches} patches {cells} cells",
            spec.id
        );
        assert!(certified, "{} not certified", spec.id);
    }
}

/// The plan is invariant under translation, quarter turns and integer
/// rescaling (cut directions are the two axes, both ways).
#[test]
fn plans_follow_rigid_motions_and_rescaling() {
    for case in [3, 8, 12, 15, 21] {
        let recipe = corpus::recipe(&corpus::spec(case, SEED));
        let reference = summary(&recipe);
        for (quarter, k, t) in [
            (0, 1, [37, -11]),
            (1, 1, [0, 0]),
            (2, 3, [5, 7]),
            (3, 2, [-4, 9]),
        ] {
            assert_eq!(
                summary(&moved(&recipe, quarter, k, t)),
                reference,
                "case {case} quarter {quarter} k {k}"
            );
        }
    }
}

#[test]
#[ignore = "diagnostic"]
fn print_corpus_native_bodies() {
    let only: Option<usize> = std::env::var("PATCH_CASE").ok().map(|v| v.parse().unwrap());
    for case in 0..24 {
        if only.is_some_and(|c| c != case) {
            continue;
        }
        let spec = corpus::spec(case, SEED);
        let recipe = corpus::recipe(&spec);
        match section_patches::native_body(&recipe) {
            Ok(body) => {
                let text = body.export_step_split_edges();
                if let (Ok(text), Ok(dir)) = (&text, std::env::var("PATCH_STEP_DIR")) {
                    std::fs::write(format!("{dir}/{}.native.step", spec.id), text).unwrap();
                    if let Ok(m) = solidcraft_trivariate::interchange::build(&recipe) {
                        if let Ok(t) = solidcraft_trivariate::step_boundary::export_step(&m) {
                            std::fs::write(format!("{dir}/{}.legacy.step", spec.id), t).unwrap();
                        }
                    }
                }
                let step = text.map(|s| s.len());
                let legacy = solidcraft_trivariate::interchange::build(&recipe)
                    .ok()
                    .and_then(|m| solidcraft_trivariate::step_boundary::export_step(&m).ok())
                    .map(|s| s.len());
                println!(
                    "{} parents {} interfaces {} regions {} step {:?} legacy step {:?}",
                    spec.id,
                    body.parents.len(),
                    body.interfaces.len(),
                    body.boundary_regions.len(),
                    step,
                    legacy
                );
            }
            Err(e) => println!("{} refused: {e}", spec.id),
        }
    }
}

/// The few-patch plan serializes as a valid native body (exact interfaces,
/// complete side coverage), one parent per patch and layer.
#[test]
fn few_patch_plans_are_valid_native_bodies() {
    for (case, parents) in [(3, 1), (8, 2), (12, 4), (13, 11), (20, 6)] {
        let spec = corpus::spec(case, SEED);
        let body = section_patches::native_body(&corpus::recipe(&spec))
            .unwrap_or_else(|e| panic!("{}: {e}", spec.id));
        assert_eq!(body.parents.len(), parents, "{}", spec.id);
        body.validate_structure().unwrap();
        let round_trip =
            solidcraft_trivariate::nurbs_body::NurbsBody::from_json(&body.to_json()).unwrap();
        assert_eq!(round_trip, body, "{}", spec.id);
    }
}

/// Every corpus body exports a closed STEP shell from its native parents
/// without conforming refinement, within the host's 1 MiB write limit.
#[test]
fn every_corpus_body_exports_a_closed_native_step() {
    for case in 0..24 {
        let spec = corpus::spec(case, SEED);
        let body = section_patches::native_body(&corpus::recipe(&spec))
            .unwrap_or_else(|e| panic!("{}: {e}", spec.id));
        let step = body
            .export_step_split_edges()
            .unwrap_or_else(|e| panic!("{}: {e}", spec.id));
        assert!(step.len() < 1 << 20, "{}: {} bytes", spec.id, step.len());
    }
}
