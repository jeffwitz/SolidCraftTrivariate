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

/// Every corpus body is cut into few patches without triangulation; the
/// bodies listed as certified stay certified. Counts are upper bounds that
/// a change must not exceed (the triangulated planner used up to 358 blocks).
#[test]
fn corpus_sections_have_few_certified_patches() {
    let open = ["gen07", "gen14", "gen19", "gen20"];
    for case in 0..24 {
        let spec = corpus::spec(case, SEED);
        let (patches, cells, certified) = summary(&corpus::recipe(&spec));
        assert!(
            patches <= 20 && cells <= 50,
            "{}: {patches} patches {cells} cells",
            spec.id
        );
        assert!(
            certified || open.contains(&spec.id.as_str()),
            "{} not certified",
            spec.id
        );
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
