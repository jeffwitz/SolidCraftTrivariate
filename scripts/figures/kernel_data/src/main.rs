//! Dump the native bodies drawn by `scripts/figures/kernel_figures.py`.
//!
//! Usage (from the repository root):
//!
//! ```sh
//! CARGO_TARGET_DIR=/tmp/kernel-figure-data cargo run --offline --release \
//!     --manifest-path scripts/figures/kernel_data/Cargo.toml -- docs/figures/kernel/data
//! ```
//!
//! Only the public library API is used: the ring planner
//! (`section_patches::native_body`), the native cap operator
//! (`section_patches::edit_cap`) and the section history
//! (`SectionHistory`). The recipes come from the shared test corpus
//! (`tests/references/edge_generality_corpus.rs`) or are written inline.

#[path = "../../../../tests/references/edge_generality_corpus.rs"]
#[allow(dead_code)]
mod corpus;

use solidcraft_trivariate::edge_ops::{EdgeOperation, RationalMeasure};
use solidcraft_trivariate::json::{self, Json};
use solidcraft_trivariate::nurbs_body::NurbsBody;
use solidcraft_trivariate::section_patches::{
    self, edit_cap, CapTreatment, NativeCapSelection, SectionHistory, TreatmentStep,
};
use std::path::Path;

/// Seed of `tests/section_patches.rs` (corpus bodies gen00-gen23).
const SEED: u64 = 0x6e0d_2026_1204;

fn mm(n: i128) -> RationalMeasure {
    RationalMeasure {
        numerator: n,
        denominator: 1,
    }
}

fn fillet(r: i128) -> EdgeOperation {
    EdgeOperation::Fillet { radius_mm: mm(r) }
}

fn write(dir: &Path, name: &str, value: &Json) {
    std::fs::write(dir.join(name), format!("{value}\n")).expect("write data file");
    println!("wrote {name}");
}

fn structure(body: &NurbsBody) -> Json {
    let s = body.validate_structure().expect("valid body");
    json::object([
        ("parents", Json::Number(s.parents.to_string())),
        ("spans", Json::Number(s.spans.to_string())),
        ("controls", Json::Number(s.controls.to_string())),
    ])
}

fn spec(holes: Vec<corpus::Hole>, id: &str) -> Json {
    corpus::recipe(&corpus::Spec {
        id: id.into(),
        outline: corpus::Outline::Rectangle,
        unit: 1,
        height: 8,
        holes,
        pocket: None,
    })
}

/// Ring body around a circular and a square hole (figure 1, figure 2).
fn ring_body(dir: &Path) {
    let recipe = spec(
        vec![corpus::Hole::Circle, corpus::Hole::Square],
        "figure-ring-two-holes",
    );
    let body = section_patches::native_body(&recipe).expect("ring body");
    write(
        dir,
        "ring_two_holes.json",
        &json::object([
            ("recipe", recipe),
            ("structure", structure(&body)),
            ("body", body.to_json()),
        ]),
    );
}

/// Parents, spans and controls of the corpus bodies (cross-check of the
/// counts quoted in the documentation).
fn corpus_counts(dir: &Path) {
    let mut rows = Vec::new();
    for case in 0..24 {
        let spec = corpus::spec(case, SEED);
        let recipe = corpus::recipe(&spec);
        let row = match section_patches::native_body(&recipe) {
            Ok(body) => structure(&body),
            Err(e) => json::object([("refusal", Json::String(e.to_string()))]),
        };
        println!("{} {row}", spec.id);
        rows.push(json::object([("id", Json::String(spec.id)), ("counts", row)]));
    }
    write(dir, "corpus_counts.json", &Json::Array(rows));
}

/// Native cap fillet on one of two square holes (figure 4).
fn native_cap(dir: &Path) {
    let recipe = spec(
        vec![corpus::Hole::Square, corpus::Hole::Square],
        "figure-native-cap",
    );
    let body = section_patches::native_body(&recipe).expect("ring body");
    let feature = body
        .boundary_regions
        .iter()
        .find(|r| r.lineage.field("operation_id").and_then(|v| v.text()).ok() == Some("hole0-op"))
        .expect("wall of the first hole")
        .feature
        .clone();
    let edit = edit_cap(
        &body,
        &NativeCapSelection {
            wall_feature: feature,
            upper: true,
        },
        fillet(1),
    )
    .expect("native cap edit");
    write(
        dir,
        "native_cap_edit.json",
        &json::object([
            ("before", body.to_json()),
            ("after", edit.body.to_json()),
            (
                "changed",
                Json::Array(edit.changed.iter().cloned().map(Json::String).collect()),
            ),
            (
                "protected_interfaces",
                Json::Number(edit.protected_interfaces.to_string()),
            ),
            ("certified_cells", Json::Number(edit.certified_cells.to_string())),
            ("structure_before", structure(&body)),
            ("structure_after", structure(&edit.body)),
        ]),
    );
}

/// Cube corner: vertical fillet R then the whole top contour with a cap
/// fillet a (torus for a < R, sphere for a = R; figure 5).
fn cube_vertex(dir: &Path) {
    let cube = json::parse(
        r#"{"base_operation_id":"cube-op","family":"sketch_layers_v2","height_mm":20,"operations":[],"outer":{"entity_ids":["a","b","c","d"],"id":"o","vertices":[[0,0],[20,0],[20,20],[0,20]]}}"#,
    )
    .expect("cube recipe");
    let mut cases = Vec::new();
    for (r, a) in [(2i128, 1i128), (2, 2)] {
        let mut history = SectionHistory::new(cube.clone()).expect("history");
        history
            .push(TreatmentStep {
                contour: "o".into(),
                first: "a".into(),
                second: "b".into(),
                operation: fillet(r),
            })
            .expect("vertical fillet");
        history
            .treat_cap(CapTreatment {
                contour: "o".into(),
                upper: true,
                operation: fillet(a),
            })
            .expect("cap fillet");
        let body = history.body().expect("body");
        cases.push(json::object([
            ("vertical_radius_mm", Json::Number(r.to_string())),
            ("cap_radius_mm", Json::Number(a.to_string())),
            ("structure", structure(&body)),
            ("body", body.to_json()),
        ]));
    }
    // a > R is refused before construction.
    let mut history = SectionHistory::new(cube).expect("history");
    history
        .push(TreatmentStep {
            contour: "o".into(),
            first: "a".into(),
            second: "b".into(),
            operation: fillet(1),
        })
        .expect("vertical fillet");
    let refusal = history
        .treat_cap(CapTreatment {
            contour: "o".into(),
            upper: true,
            operation: fillet(2),
        })
        .err()
        .unwrap_or("accepted");
    write(
        dir,
        "cube_vertex.json",
        &json::object([
            ("cases", Json::Array(cases)),
            ("refusal_a_greater_than_r", Json::String(refusal.into())),
        ]),
    );
}

fn main() {
    let out = std::env::args().nth(1).expect("output directory");
    let dir = Path::new(&out);
    std::fs::create_dir_all(dir).expect("output directory");
    ring_body(dir);
    native_cap(dir);
    cube_vertex(dir);
    if std::env::var("CORPUS_COUNTS").is_ok() {
        corpus_counts(dir);
    }
}
