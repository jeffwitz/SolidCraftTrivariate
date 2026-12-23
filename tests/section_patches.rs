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
    let plan = section_patches::plan_merged(recipe).expect("few-patch plan");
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
                let controls: usize = body.parents.iter().map(|p| p.controls.len()).sum();
                println!(
                    "{} parents {} controls {controls} interfaces {} regions {} step {:?} legacy step {:?}",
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

/// The ring plan serializes as a valid native body (exact interfaces,
/// complete side coverage), one parent per patch and layer.
#[test]
fn few_patch_plans_are_valid_native_bodies() {
    for (case, parents) in [(3, 2), (8, 4), (12, 8), (13, 25), (20, 12)] {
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

/// Independent exact de Boor evaluation of a recipe NURBS entity.
fn entity_point(entity: &Json, t: &num_rational::BigRational) -> [num_rational::BigRational; 2] {
    use num_rational::BigRational as Q;
    let p: usize = entity.field("degree").unwrap().number().unwrap();
    let knots: Vec<Q> = entity
        .field("knots")
        .unwrap()
        .items()
        .unwrap()
        .iter()
        .map(|k| Q::from_integer(k.number::<i64>().unwrap().into()))
        .collect();
    let controls: Vec<[Q; 3]> = entity
        .field("controls")
        .unwrap()
        .items()
        .unwrap()
        .iter()
        .map(|c| {
            let c = c.items().unwrap();
            std::array::from_fn(|k| Q::from_integer(c[k].number::<i64>().unwrap().into()))
        })
        .collect();
    let n = controls.len();
    let span = (p..n)
        .rfind(|&i| knots[i] <= *t && (*t < knots[i + 1] || i == n - 1))
        .unwrap();
    let mut d: Vec<[Q; 3]> = (0..=p).map(|j| controls[span - p + j].clone()).collect();
    for r in 1..=p {
        for j in (r..=p).rev() {
            let i = span - p + j;
            let a = (t - &knots[i]) / (&knots[i + p + 1 - r] - &knots[i]);
            d[j] = std::array::from_fn(|k| {
                (Q::from_integer(1.into()) - &a) * &d[j - 1][k] + &a * &d[j][k]
            });
        }
    }
    [&d[p][0] / &d[p][2], &d[p][1] / &d[p][2]]
}

/// The source domain of every curved design region transports exactly onto
/// its source entity: the region's two ends and midpoint are the entity's
/// points at the corresponding source parameters.
#[test]
fn curved_walls_carry_exact_source_domains() {
    use num_rational::BigRational as Q;
    use solidcraft_trivariate::constraint_system::Ratio;
    let q = |r: Ratio| Q::new(r.numerator().into(), r.denominator().into());
    let json_q = |v: &Json| {
        Q::new(
            v.field("numerator")
                .unwrap()
                .number::<i128>()
                .unwrap()
                .into(),
            v.field("denominator")
                .unwrap()
                .number::<i128>()
                .unwrap()
                .into(),
        )
    };
    for case in [12, 20] {
        let recipe = corpus::recipe(&corpus::spec(case, SEED));
        let body = section_patches::native_body(&recipe).unwrap();
        let entity = |id: &str| -> Json {
            for op in recipe.field("operations").unwrap().items().unwrap() {
                if let Ok(es) = op.field("nurbs_entities") {
                    for e in es.items().unwrap() {
                        if e.field("id").unwrap().text().unwrap() == id {
                            return e.clone();
                        }
                    }
                }
            }
            panic!("no entity {id}")
        };
        let mut checked = 0;
        for region in &body.boundary_regions {
            let Ok(domain) = region.metadata.field("source_domain") else {
                continue;
            };
            let curve = entity(domain.field("entity_id").unwrap().text().unwrap());
            let interval: Vec<Q> = domain
                .field("oriented_subinterval")
                .unwrap()
                .items()
                .unwrap()
                .iter()
                .map(json_q)
                .collect();
            let r = &region.region;
            let parent = body.parent(&r.parent_id).unwrap();
            let [lo, hi] = r.domain[0].map(q);
            let half = Q::new(1.into(), 2.into());
            for s in [
                Q::from_integer(0.into()),
                half.clone(),
                Q::from_integer(1.into()),
            ] {
                let along = &lo + &s * (&hi - &lo);
                let mut parameters = [Ratio::zero(); 3];
                parameters[r.axis] = if r.upper { Ratio::one() } else { Ratio::zero() };
                let tangent = if r.axis == 0 { 1 } else { 0 };
                parameters[tangent] = Ratio::new(
                    along.numer().try_into().unwrap(),
                    along.denom().try_into().unwrap(),
                )
                .unwrap();
                let point = parent.evaluate(parameters).unwrap().point;
                let t = &interval[0] + &s * (&interval[1] - &interval[0]);
                let expected = entity_point(&curve, &t);
                assert_eq!(
                    [point[0].clone(), point[1].clone()],
                    expected,
                    "case {case} region {:?}",
                    r
                );
            }
            checked += 1;
        }
        assert!(checked > 0, "case {case}: no curved region");
    }
}

fn polygon_corners(recipe: &Json) -> Vec<(String, String, String)> {
    let mut out = Vec::new();
    let contours = std::iter::once(recipe.field("outer").unwrap().clone()).chain(
        recipe
            .field("operations")
            .unwrap()
            .items()
            .unwrap()
            .iter()
            .cloned(),
    );
    for contour in contours {
        let Ok(ids) = contour.field("entity_ids") else {
            continue;
        };
        let ids: Vec<String> = ids
            .items()
            .unwrap()
            .iter()
            .map(|v| v.text().unwrap().to_owned())
            .collect();
        let id = contour.field("id").unwrap().text().unwrap().to_owned();
        for k in 0..ids.len() {
            out.push((
                id.clone(),
                ids[(k + ids.len() - 1) % ids.len()].clone(),
                ids[k].clone(),
            ));
        }
    }
    out
}

fn measure(n: i128, d: i128) -> solidcraft_trivariate::edge_ops::RationalMeasure {
    solidcraft_trivariate::edge_ops::RationalMeasure {
        numerator: n,
        denominator: d,
    }
}

#[test]
#[ignore = "diagnostic"]
fn print_corpus_vertex_treatments() {
    use solidcraft_trivariate::edge_ops::EdgeOperation;
    let only: Option<usize> = std::env::var("PATCH_CASE").ok().map(|v| v.parse().unwrap());
    let operations = [
        (
            "fillet",
            EdgeOperation::Fillet {
                radius_mm: measure(1, 2),
            },
        ),
        (
            "chamfer(s,s)",
            EdgeOperation::Chamfer {
                setback_first_mm: measure(1, 2),
                setback_second_mm: measure(1, 2),
            },
        ),
        (
            "chamfer(s,2s)",
            EdgeOperation::Chamfer {
                setback_first_mm: measure(1, 2),
                setback_second_mm: measure(1, 1),
            },
        ),
    ];
    let mut totals = std::collections::BTreeMap::<String, usize>::new();
    for case in 0..24 {
        if only.is_some_and(|c| c != case) {
            continue;
        }
        let recipe = corpus::recipe(&corpus::spec(case, SEED));
        for (contour, first, second) in polygon_corners(&recipe) {
            for (name, operation) in &operations {
                let treatment = section_patches::VertexTreatment {
                    contour: &contour,
                    first: &first,
                    second: &second,
                    operation: *operation,
                };
                let outcome = section_patches::treat_vertex(&recipe, &treatment)
                    .and_then(|r| {
                        if std::env::var("PATCH_MODE").is_ok_and(|m| m == "rings") {
                            section_patches::native_body_rings(&r)
                        } else {
                            section_patches::native_body(&r)
                        }
                    })
                    .and_then(|b| b.export_step_split_edges().map(|_| ()).map_err(|_| "step"));
                let key = match outcome {
                    Ok(()) => "ok".to_owned(),
                    Err(e) => {
                        println!("gen{case:02} {contour} {first}|{second} {name}: {e}");
                        e.to_owned()
                    }
                };
                *totals.entry(key).or_default() += 1;
            }
        }
    }
    println!("TOTALS {totals:?}");
}

/// Diagnostic: one treatment with detailed errors (PATCH_CASE, PATCH_CONTOUR,
/// PATCH_FIRST, PATCH_SECOND, PATCH_OP = fillet | chamfer | chamfer2).
#[test]
#[ignore = "diagnostic"]
fn print_one_vertex_treatment() {
    use solidcraft_trivariate::edge_ops::EdgeOperation;
    let var = |k: &str| std::env::var(k).unwrap();
    let recipe = corpus::recipe(&corpus::spec(var("PATCH_CASE").parse().unwrap(), SEED));
    let operation = match var("PATCH_OP").as_str() {
        "fillet" => EdgeOperation::Fillet {
            radius_mm: measure(1, 2),
        },
        "chamfer" => EdgeOperation::Chamfer {
            setback_first_mm: measure(1, 2),
            setback_second_mm: measure(1, 2),
        },
        _ => EdgeOperation::Chamfer {
            setback_first_mm: measure(1, 2),
            setback_second_mm: measure(1, 1),
        },
    };
    let (contour, first, second) = (
        var("PATCH_CONTOUR"),
        var("PATCH_FIRST"),
        var("PATCH_SECOND"),
    );
    let treated = section_patches::treat_vertex(
        &recipe,
        &section_patches::VertexTreatment {
            contour: &contour,
            first: &first,
            second: &second,
            operation,
        },
    )
    .unwrap();
    let plan = section_patches::plan(&treated);
    println!(
        "plan: {:?}",
        plan.as_ref().map(|p| (p.patches.len(), p.certified()))
    );
    let body = section_patches::native_body(&treated);
    println!("body: {:?}", body.as_ref().map(|b| b.parents.len()));
    if let Ok(body) = body {
        println!(
            "step: {:?}",
            body.export_step_split_edges().map(|s| s.len())
        );
    }
}

#[test]
#[ignore = "diagnostic"]
fn print_corpus_conforming() {
    let only: Option<usize> = std::env::var("PATCH_CASE").ok().map(|v| v.parse().unwrap());
    for case in 0..24 {
        if only.is_some_and(|c| c != case) {
            continue;
        }
        let spec = corpus::spec(case, SEED);
        let recipe = corpus::recipe(&spec);
        let rings = std::env::var("PATCH_MODE").is_ok_and(|m| m == "rings");
        let planned = if rings {
            section_patches::plan_rings(&recipe)
        } else {
            section_patches::plan_conforming(&recipe)
        };
        let plan = match planned {
            Ok(p) => p,
            Err(e) => {
                println!("{} plan refused: {e}", spec.id);
                continue;
            }
        };
        let uncertified = plan
            .patches
            .iter()
            .filter(|p| p.patch.status != section_patches::CertificateStatus::Valid)
            .count();
        let body = if rings {
            section_patches::native_body_rings(&recipe)
        } else {
            section_patches::native_body_conforming(&recipe)
        };
        let summary = match &body {
            Ok(b) => {
                let controls: usize = b.parents.iter().map(|p| p.controls.len()).sum();
                let view = b.export_step().map(|s| s.len());
                let split = b.export_step_split_edges().map(|s| s.len());
                format!(
                    "parents {} controls {controls} conforming-view {:?} split {:?}",
                    b.parents.len(),
                    view,
                    split
                )
            }
            Err(e) => format!("body refused: {e}"),
        };
        println!(
            "{} faces {} cuts {} patches {} uncertified {uncertified} {summary}",
            spec.id,
            plan.faces,
            plan.cuts,
            plan.patches.len()
        );
    }
}

/// Ring planner (owner model): every corpus body gives a conforming native
/// body, every cell certified, with a closed STEP shell under 1 MiB.
#[test]
fn every_corpus_body_has_a_conforming_ring_body() {
    for case in 0..24 {
        let spec = corpus::spec(case, SEED);
        let recipe = corpus::recipe(&spec);
        let body = section_patches::native_body_rings(&recipe)
            .unwrap_or_else(|e| panic!("{}: {e}", spec.id));
        body.validate_structure().unwrap();
        let step = body
            .export_step_split_edges()
            .unwrap_or_else(|e| panic!("{}: {e}", spec.id));
        assert!(step.len() < 1 << 20, "{}: {} bytes", spec.id, step.len());
        if let Ok(dir) = std::env::var("PATCH_STEP_DIR") {
            std::fs::write(format!("{dir}/{}.rings.step", spec.id), step).unwrap();
        }
    }
}

/// The ring plan follows translations, quarter turns and rescaling.
#[test]
fn ring_plans_follow_rigid_motions_and_rescaling() {
    let count = |r: &Json| {
        let p = section_patches::plan_rings(r).unwrap();
        let cells: usize = p.patches.iter().map(|x| x.patch.cells.len()).sum();
        (p.patches.len(), cells)
    };
    for case in [3, 7, 8, 12, 15, 19, 21] {
        let recipe = corpus::recipe(&corpus::spec(case, SEED));
        let reference = count(&recipe);
        for (quarter, k, t) in [
            (0, 1, [37, -11]),
            (1, 1, [0, 0]),
            (2, 2, [5, -3]),
            (3, 2, [-4, 9]),
        ] {
            assert_eq!(
                count(&moved(&recipe, quarter, k, t)),
                reference,
                "case {case} quarter {quarter}"
            );
        }
    }
}

/// Vertical edge treatments on ring bodies: one representative per rule
/// (reentrant chamfer whose diagonal cut would reach a hole, reentrant
/// fillet as a concave arc, reentrant corner already reached by a cut,
/// convex fillet as a rounded corner, reentrant fillet next to a hole,
/// fillet and chamfer of a polygonal hole corner), with rotated and
/// rescaled copies.
#[test]
fn treated_corners_give_conforming_ring_bodies() {
    use solidcraft_trivariate::edge_ops::EdgeOperation;
    let fillet = EdgeOperation::Fillet {
        radius_mm: measure(1, 2),
    };
    let chamfer = EdgeOperation::Chamfer {
        setback_first_mm: measure(1, 2),
        setback_second_mm: measure(1, 2),
    };
    // (case, contour, entity prefix, first, second, operation); `None`
    // contour: the outline.
    let cases = [
        (10, None, "3", "4", chamfer),
        (10, None, "3", "4", fillet),
        (17, None, "3", "4", chamfer),
        (23, None, "3", "4", chamfer),
        (17, None, "4", "5", fillet),
        (14, None, "0", "1", fillet),
        (15, None, "2", "3", fillet),
        (19, Some("hole1"), "0", "1", fillet),
        (19, Some("hole1"), "0", "1", chamfer),
        (23, None, "0", "1", fillet),
        (23, None, "3", "4", fillet),
    ];
    for (case, contour, first, second, operation) in cases {
        let spec = corpus::spec(case, SEED);
        let recipe = corpus::recipe(&spec);
        let (contour, prefix) = match contour {
            None => (
                format!("{}-outline", spec.id),
                format!("{}-outline", spec.id),
            ),
            Some(c) => (c.to_string(), format!("{c}-edge")),
        };
        let treated = section_patches::treat_vertex(
            &recipe,
            &section_patches::VertexTreatment {
                contour: &contour,
                first: &format!("{prefix}-{first}"),
                second: &format!("{prefix}-{second}"),
                operation,
            },
        )
        .unwrap();
        for (quarter, k, t) in [(0, 1, [0, 0]), (1, 2, [7, -5])] {
            let r = moved(&treated, quarter, k, t);
            let body = section_patches::native_body(&r)
                .unwrap_or_else(|e| panic!("{} {first}|{second} q{quarter}: {e}", spec.id));
            body.validate_structure().unwrap();
        }
    }
}

/// Edit chain on a ring body (owner decision B): a fillet, a chamfer on the
/// adjacent corner (the two treatments share an edge), replacement of the
/// first with replay of the second, a refused edit that leaves the state
/// unchanged, undo and redo by states, save and reopen, then more edits.
#[test]
fn treatment_histories_replay_replace_undo_and_reopen() {
    use section_patches::{SectionHistory, TreatmentStep};
    use solidcraft_trivariate::edge_ops::EdgeOperation;
    let spec = corpus::spec(17, SEED);
    let outline = format!("{}-outline", spec.id);
    let step = |a: u8, b: u8, operation| TreatmentStep {
        contour: outline.clone(),
        first: format!("{outline}-{a}"),
        second: format!("{outline}-{b}"),
        operation,
    };
    let fillet = |n, d| EdgeOperation::Fillet {
        radius_mm: measure(n, d),
    };
    let chamfer = EdgeOperation::Chamfer {
        setback_first_mm: measure(1, 2),
        setback_second_mm: measure(1, 1),
    };
    let mut history = SectionHistory::new(corpus::recipe(&spec)).unwrap();
    let mut states = vec![history.clone()];
    history.push(step(4, 5, fillet(1, 2))).unwrap();
    states.push(history.clone());
    history.push(step(5, 6, chamfer)).unwrap();
    states.push(history.clone());
    // Replace the first treatment; the chamfer is replayed on the edge the
    // fillet shortened.
    history.replace(0, fillet(1, 1)).unwrap();
    assert_eq!(history.steps()[1], step(5, 6, chamfer));
    states.push(history.clone());
    let replaced = history.body().unwrap();
    // A refusal (radius larger than the edges) leaves the history unchanged.
    let before = history.clone();
    assert!(history.replace(0, fillet(1000, 1)).is_err());
    assert_eq!(history, before);
    // Undo to every earlier state and redo: identical bodies.
    let bodies: Vec<_> = states.iter().map(|s| s.body().unwrap()).collect();
    for (s, b) in states.iter().zip(&bodies).rev() {
        assert_eq!(&s.body().unwrap(), b);
    }
    assert_eq!(states.last().unwrap().body().unwrap(), replaced);
    assert_ne!(bodies[1], bodies[2]);
    // Save, reopen, continue editing.
    let saved = history.to_json().to_string();
    let mut reopened =
        SectionHistory::from_json(&solidcraft_trivariate::json::parse(&saved).unwrap()).unwrap();
    assert_eq!(reopened, history);
    assert_eq!(reopened.body().unwrap(), replaced);
    reopened.push(step(0, 1, fillet(1, 2))).unwrap();
    reopened.remove(0).unwrap();
    assert_eq!(reopened.steps().len(), 2);
    reopened.body().unwrap().export_step_split_edges().unwrap();
}

/// Writes the split-edge STEP of corpus case `PATCH_CASE` to `PATCH_OUT`.
#[test]
#[ignore = "diagnostic"]
fn write_ring_step() {
    let case: usize = std::env::var("PATCH_CASE").unwrap().parse().unwrap();
    let body = section_patches::native_body(&corpus::recipe(&corpus::spec(case, SEED))).unwrap();
    std::fs::write(
        std::env::var("PATCH_OUT").unwrap(),
        if std::env::var("PATCH_LEGACY").is_ok() {
            body.export_step().unwrap()
        } else {
            body.export_step_split_edges().unwrap()
        },
    )
    .unwrap();
}

/// Prints the recipe of corpus case `PATCH_CASE`.
#[test]
#[ignore = "diagnostic"]
fn print_recipe() {
    let case: usize = std::env::var("PATCH_CASE").unwrap().parse().unwrap();
    println!("{}", corpus::recipe(&corpus::spec(case, SEED)));
}

/// Host picks: two faces of the split-edge STEP resolve to the corner
/// between their sketch entities (with its exact point), or to the
/// treatment whose profile they touch; faces of one wall are refused.
#[test]
fn host_face_pairs_resolve_corners_and_treatments() {
    use section_patches::{CornerTarget, SectionHistory, TreatmentStep};
    use solidcraft_trivariate::edge_ops::EdgeOperation;
    let spec = corpus::spec(3, SEED);
    let outline = format!("{}-outline", spec.id);
    let mut history = SectionHistory::new(corpus::recipe(&spec)).unwrap();
    // Find the faces of the walls of entities 1 and 2 (corner (40, 14)) by
    // their STEP labels (independent of the lineage lookup): every wall
    // face of the outline; try the pairs.
    let faces = |h: &SectionHistory| {
        let step = h.body().unwrap().export_step_split_edges().unwrap();
        step.lines()
            .filter(|l| l.contains("ADVANCED_FACE("))
            .count()
    };
    let n = faces(&history);
    let mut corners = Vec::new();
    let resolver = history.pick_resolver().unwrap();
    for i in 0..n {
        for j in 0..n {
            if let Ok(pick) = resolver.resolve([i, j]) {
                corners.push(pick);
            }
        }
    }
    let at = |x: f64, y: f64| {
        corners
            .iter()
            .find(|p| (p.point_mm[0] - x).abs() < 1e-12 && (p.point_mm[1] - y).abs() < 1e-12)
            .unwrap_or_else(|| panic!("no pick at ({x}, {y})"))
            .target
            .clone()
    };
    assert_eq!(
        at(40.0, 14.0),
        CornerTarget::Corner {
            contour: outline.clone(),
            first: format!("{outline}-1"),
            second: format!("{outline}-2"),
        }
    );
    // Every outline vertex of the L is reachable.
    for (x, y) in [
        (0., 0.),
        (40., 0.),
        (40., 14.),
        (14., 14.),
        (14., 36.),
        (0., 36.),
    ] {
        at(x, y);
    }
    history
        .push(TreatmentStep {
            contour: outline.clone(),
            first: format!("{outline}-1"),
            second: format!("{outline}-2"),
            operation: EdgeOperation::Fillet {
                radius_mm: measure(1, 1),
            },
        })
        .unwrap();
    let n = faces(&history);
    let mut found = false;
    let resolver = history.pick_resolver().unwrap();
    for i in 0..n {
        for j in 0..n {
            if let Ok(pick) = resolver.resolve([i, j]) {
                if pick.target == CornerTarget::Treatment(0) {
                    // A contact of the fillet: (39, 14) or (40, 13).
                    let p = pick.point_mm;
                    assert!(
                        (p[0] - 39.0).abs() < 1e-12 && (p[1] - 14.0).abs() < 1e-12
                            || (p[0] - 40.0).abs() < 1e-12 && (p[1] - 13.0).abs() < 1e-12,
                        "{p:?}"
                    );
                    found = true;
                }
            } else if i == j {
                assert!(resolver.resolve([i, j]).is_err());
            }
        }
    }
    assert!(found);
}

/// A host sketch (off-grid rectangle, closed cubic spline hole of three
/// spans) becomes a section recipe; the ring planner builds it and its
/// off-grid corners take a fillet and a chamfer by curve id.
#[test]
fn host_sketch_spans_build_and_treat_off_grid_corners() {
    use section_patches::{SectionHistory, TreatmentStep};
    use solidcraft_trivariate::edge_ops::{EdgeOperation, RationalMeasure};
    let h = |x: f64, y: f64| [x, y, 1.0];
    let line = |a: [f64; 2], b: [f64; 2]| vec![h(a[0], a[1]), h(b[0], b[1])];
    let (lo, hi) = ([-17.0, -12.5], [38.5, 17.0]);
    let mut spans = vec![
        line(lo, [hi[0], lo[1]]),
        line([hi[0], lo[1]], hi),
        line(hi, [lo[0], hi[1]]),
        line([lo[0], hi[1]], lo),
    ];
    let mut ids: Vec<String> = ["l1", "l2", "l3", "l4"].map(String::from).to_vec();
    // Closed G1 cubic around (10, 3): three spans with collinear handles.
    // Three cubic spans close to a circle of radius 6 around (10, 4).
    let p = [[10.0, 10.0], [4.803847577, 1.0], [15.196152423, 1.0]];
    let t = [[-13.856, 0.0], [6.928, -12.0], [6.928, 12.0]];
    for k in 0..3 {
        let (a, b) = (p[k], p[(k + 1) % 3]);
        let (ta, tb) = (t[k], t[(k + 1) % 3]);
        spans.push(vec![
            h(a[0], a[1]),
            h(a[0] + ta[0] / 3.0, a[1] + ta[1] / 3.0),
            h(b[0] - tb[0] / 3.0, b[1] - tb[1] / 3.0),
            h(b[0], b[1]),
        ]);
        ids.push("s1".into());
    }
    let recipe = section_patches::section_recipe_from_spans(&spans, &ids, 12.0, "sketch3").unwrap();
    let mut history = SectionHistory::new(recipe).unwrap();
    let half = RationalMeasure {
        numerator: 1,
        denominator: 1,
    };
    let step = |first: &str, second: &str, operation| TreatmentStep {
        contour: "sketch3-outline".into(),
        first: first.into(),
        second: second.into(),
        operation,
    };
    history
        .push(step("l1", "l2", EdgeOperation::Fillet { radius_mm: half }))
        .unwrap();
    history
        .push(step(
            "l3",
            "l4",
            EdgeOperation::Chamfer {
                setback_first_mm: half,
                setback_second_mm: half,
            },
        ))
        .unwrap();
    history.body().unwrap().export_step_split_edges().unwrap();
}

#[test]
#[ignore = "diagnostic"]
fn print_host_sketch_variants() {
    let h = |x: f64, y: f64| [x, y, 1.0];
    let line = |a: [f64; 2], b: [f64; 2]| vec![h(a[0], a[1]), h(b[0], b[1])];
    let (lo, hi) = ([-17.0, -12.5], [38.5, 17.0]);
    let rect = vec![
        line(lo, [hi[0], lo[1]]),
        line([hi[0], lo[1]], hi),
        line(hi, [lo[0], hi[1]]),
        line([lo[0], hi[1]], lo),
    ];
    let ids4: Vec<String> = ["l1", "l2", "l3", "l4"].map(String::from).to_vec();
    // Three cubic spans close to a circle of radius 6 around (10, 4).
    let p = [[10.0, 10.0], [4.803847577, 1.0], [15.196152423, 1.0]];
    let t = [[-13.856, 0.0], [6.928, -12.0], [6.928, 12.0]];
    for (name, curved, reverse) in [
        ("triangle", false, false),
        ("spline", true, false),
        ("spline reversed", true, true),
    ] {
        let mut spans = rect.clone();
        let mut ids = ids4.clone();
        for k in 0..3 {
            let (a, b) = (p[k], p[(k + 1) % 3]);
            let (ta, tb) = (t[k], t[(k + 1) % 3]);
            let mut s = if curved {
                vec![
                    h(a[0], a[1]),
                    h(a[0] + ta[0] / 3.0, a[1] + ta[1] / 3.0),
                    h(b[0] - tb[0] / 3.0, b[1] - tb[1] / 3.0),
                    h(b[0], b[1]),
                ]
            } else {
                line(a, b)
            };
            if reverse {
                s.reverse();
            }
            spans.push(s);
            ids.push(format!("s{k}"));
        }
        let recipe = section_patches::section_recipe_from_spans(&spans, &ids, 12.0, "sk").unwrap();
        println!(
            "{name}: {:?}",
            section_patches::native_body(&recipe).map(|b| b.parents.len())
        );
        if name == "spline" {
            println!("{recipe}");
        }
    }
}

/// An off-grid corner (half-millimetre coordinates) takes an exact circular
/// fillet: the profile midpoint lies on the circle of the radius around the
/// centre (a per-control normalization of the scaled profile once turned
/// the rational arc into a parabola).
#[test]
fn off_grid_fillets_stay_circular() {
    use num_rational::BigRational as Q;
    use solidcraft_trivariate::edge_ops::{EdgeOperation, RationalMeasure};
    let recipe = solidcraft_trivariate::json::parse(r#"{"base_operation_id":"o","family":"sketch_layers_v2","height_mm":12,"operations":[],"outer":{"id":"r","nurbs_entities":[{"controls":[[-34,-25,2],[77,-25,2]],"degree":1,"id":"l1","knots":[0,0,1,1]},{"controls":[[77,-25,2],[77,34,2]],"degree":1,"id":"l2","knots":[0,0,1,1]},{"controls":[[77,34,2],[-34,34,2]],"degree":1,"id":"l3","knots":[0,0,1,1]},{"controls":[[-34,34,2],[-34,-25,2]],"degree":1,"id":"l4","knots":[0,0,1,1]}]}}"#).unwrap();
    let treated = section_patches::treat_vertex(
        &recipe,
        &section_patches::VertexTreatment {
            contour: "r",
            first: "l4",
            second: "l1",
            operation: EdgeOperation::Fillet {
                radius_mm: RationalMeasure {
                    numerator: 2,
                    denominator: 1,
                },
            },
        },
    )
    .unwrap();
    let entities = treated
        .field("outer")
        .unwrap()
        .field("nurbs_entities")
        .unwrap()
        .items()
        .unwrap();
    let profile = entities
        .iter()
        .find(|e| e.field("corner_treatment").is_ok())
        .unwrap();
    // Exact midpoint (t = 1/2) of the quadratic, distance to the centre
    // (-15, -10.5) equals 2.
    let p = entity_point(profile, &Q::new(1.into(), 2.into()));
    let (dx, dy) = (
        &p[0] + Q::from_integer(15.into()),
        &p[1] + Q::new(21.into(), 2.into()),
    );
    assert_eq!(&dx * &dx + &dy * &dy, Q::from_integer(4.into()));
}

/// Every fillet profile of every polygon corner of the corpus is an exact
/// circular arc of the requested radius: the circle through P(0), P(1/2),
/// P(1) (exact circumcentre) also holds P(1/4) and P(3/4), and its radius
/// is the requested one.
#[test]
fn corpus_fillet_profiles_are_exact_circles() {
    use num_rational::BigRational as Q;
    use solidcraft_trivariate::edge_ops::EdgeOperation;
    let q = |n: i64, d: i64| Q::new(n.into(), d.into());
    let mut checked = 0;
    for case in 0..24 {
        let recipe = corpus::recipe(&corpus::spec(case, SEED));
        for (contour, first, second) in polygon_corners(&recipe) {
            let Ok(treated) = section_patches::treat_vertex(
                &recipe,
                &section_patches::VertexTreatment {
                    contour: &contour,
                    first: &first,
                    second: &second,
                    operation: EdgeOperation::Fillet {
                        radius_mm: measure(1, 2),
                    },
                },
            ) else {
                continue;
            };
            let mut contours = vec![treated.field("outer").unwrap().clone()];
            contours.extend(
                treated
                    .field("operations")
                    .unwrap()
                    .items()
                    .unwrap()
                    .iter()
                    .cloned(),
            );
            let profile = contours
                .iter()
                .filter_map(|c| c.field("nurbs_entities").ok())
                .flat_map(|l| l.items().unwrap().to_vec())
                .find(|e| e.field("corner_treatment").is_ok())
                .unwrap();
            let p = |t: Q| entity_point(&profile, &t);
            let (a, b, c) = (p(q(0, 1)), p(q(1, 2)), p(q(1, 1)));
            // Circumcentre of a, b, c.
            let d = q(2, 1)
                * (&a[0] * (&b[1] - &c[1]) + &b[0] * (&c[1] - &a[1]) + &c[0] * (&a[1] - &b[1]));
            let n = |v: &[Q; 2]| &v[0] * &v[0] + &v[1] * &v[1];
            let ux =
                (n(&a) * (&b[1] - &c[1]) + n(&b) * (&c[1] - &a[1]) + n(&c) * (&a[1] - &b[1])) / &d;
            let uy =
                (n(&a) * (&c[0] - &b[0]) + n(&b) * (&a[0] - &c[0]) + n(&c) * (&b[0] - &a[0])) / &d;
            let r2 = |v: &[Q; 2]| (&v[0] - &ux) * (&v[0] - &ux) + (&v[1] - &uy) * (&v[1] - &uy);
            assert_eq!(r2(&a), q(1, 4), "gen{case:02} {first}|{second}: radius");
            for t in [q(1, 4), q(3, 4)] {
                assert_eq!(
                    r2(&p(t)),
                    q(1, 4),
                    "gen{case:02} {first}|{second}: not a circle"
                );
            }
            checked += 1;
        }
    }
    assert!(checked >= 50, "{checked} fillets checked");
}

/// Cap faces of every corpus ring body are exported as planes (a cap cell
/// with a corner on a straight boundary has a flat parametrization corner,
/// which hosts reject on a B-spline surface).
#[test]
fn ring_body_caps_are_exported_as_planes() {
    for case in 0..24 {
        let spec = corpus::spec(case, SEED);
        let step = section_patches::native_body(&corpus::recipe(&spec))
            .unwrap()
            .export_step_split_edges()
            .unwrap();
        let entity = |id: &str| {
            step.lines()
                .find(|l| l.starts_with(&format!("#{id} = ")))
                .unwrap_or_else(|| panic!("{}: entity {id}", spec.id))
                .to_owned()
        };
        let mut caps = 0;
        for line in step.lines().filter(|l| l.contains("ADVANCED_FACE('")) {
            let label = line.split('\'').nth(1).unwrap();
            if !(label.starts_with("start:") || label.starts_with("end:")) {
                continue;
            }
            let surface = line.rsplit(",#").next().unwrap().split(',').next().unwrap();
            assert!(
                entity(surface).contains("PLANE("),
                "{}: {label} is not a plane",
                spec.id
            );
            caps += 1;
        }
        assert!(caps >= 2, "{}", spec.id);
    }
}

#[test]
#[ignore = "diagnostic"]
fn print_legacy_cap_bridge() {
    use solidcraft_trivariate::edge_ops::*;
    let user = {
        let h = |x: f64, y: f64| [x, y, 1.0];
        let line = |a: [f64; 2], b: [f64; 2]| vec![h(a[0], a[1]), h(b[0], b[1])];
        let (lo, hi) = ([-17.0, -12.5], [38.5, 17.0]);
        let mut spans = vec![
            line(lo, [hi[0], lo[1]]),
            line([hi[0], lo[1]], hi),
            line(hi, [lo[0], hi[1]]),
            line([lo[0], hi[1]], lo),
        ];
        let mut ids: Vec<String> = ["l1", "l2", "l3", "l4"].map(String::from).to_vec();
        let p = [[10.0, 10.0], [4.803847577, 1.0], [15.196152423, 1.0]];
        let t = [[-13.856, 0.0], [6.928, -12.0], [6.928, 12.0]];
        for k in 0..3 {
            let (a, b) = (p[k], p[(k + 1) % 3]);
            let (ta, tb) = (t[k], t[(k + 1) % 3]);
            spans.push(vec![
                h(a[0], a[1]),
                h(a[0] + ta[0] / 3.0, a[1] + ta[1] / 3.0),
                h(b[0] - tb[0] / 3.0, b[1] - tb[1] / 3.0),
                h(b[0], b[1]),
            ]);
            ids.push("s1".into());
        }
        section_patches::section_recipe_from_spans(&spans, &ids, 12.0, "sketch3").unwrap()
    };
    let cases = vec![
        ("gen03", corpus::recipe(&corpus::spec(3, SEED))),
        ("gen17", corpus::recipe(&corpus::spec(17, SEED))),
        ("user", user),
    ];
    for (name, recipe) in cases {
        let op = recipe
            .field("base_operation_id")
            .unwrap()
            .text()
            .unwrap()
            .to_owned();
        let outer = recipe.field("outer").unwrap();
        let entities: Vec<String> = match outer.field("entity_ids") {
            Ok(ids) => ids
                .items()
                .unwrap()
                .iter()
                .map(|v| v.text().unwrap().to_owned())
                .collect(),
            Err(_) => outer
                .field("nurbs_entities")
                .unwrap()
                .items()
                .unwrap()
                .iter()
                .map(|e| e.field("id").unwrap().text().unwrap().to_owned())
                .collect(),
        };
        let first_entity = match outer.field("entity_ids") {
            Ok(ids) => ids.items().unwrap()[0].text().unwrap().to_owned(),
            Err(_) => outer.field("nurbs_entities").unwrap().items().unwrap()[0]
                .field("id")
                .unwrap()
                .text()
                .unwrap()
                .to_owned(),
        };
        let model = solidcraft_trivariate::interchange::build(&recipe);
        let Ok(model) = model else {
            println!("{name}: legacy build refused {:?}", model.err());
            continue;
        };
        let request = EdgeTreatmentRequest {
            operand: model,
            selection: EdgeTreatmentSelection {
                target: if std::env::var("BRIDGE_OUTER").is_ok() {
                    SelectionTarget::OuterCapEdges {
                        design_face: request::design_face_name(&op, "cap_end", None),
                        lateral_faces: std::array::from_fn(|k| {
                            request::design_face_name(
                                &op,
                                "lateral",
                                Some(&entities[k % entities.len()]),
                            )
                        }),
                    }
                } else {
                    SelectionTarget::Edge {
                        adjacent_design_faces: [
                            request::design_face_name(&op, "cap_end", None),
                            request::design_face_name(&op, "lateral", Some(&first_entity)),
                        ],
                        piece_index: 0,
                    }
                },
                include_tangent_chain: None,
            },
            operation: EdgeOperation::Fillet {
                radius_mm: RationalMeasure {
                    numerator: 1,
                    denominator: 1,
                },
            },
            regularity: RegularityMode::Geometric,
            approximation_override_mm: None,
        };
        match treat_edges(request) {
            EdgeTreatmentOutcome::Accepted { .. } => println!("{name}: accepted"),
            EdgeTreatmentOutcome::Refused { code, details, .. } => {
                println!("{name}: refused {code:?} {}", details.explanation)
            }
        }
    }
}

/// Volume of a native body by Gauss-Legendre quadrature (5 points per
/// direction) of the Jacobian over every Bézier cell (independent float
/// oracle).
fn body_volume(body: &solidcraft_trivariate::nurbs_body::NurbsBody) -> f64 {
    let gauss = [
        (-0.906_179_845_938_664, 0.236_926_885_056_189),
        (-0.538_469_310_105_683, 0.478_628_670_499_366),
        (0.0, 0.568_888_888_888_889),
        (0.538_469_310_105_683, 0.478_628_670_499_366),
        (0.906_179_845_938_664, 0.236_926_885_056_189),
    ];
    let bern = |n: usize, i: usize, t: f64| {
        let mut c = 1.0;
        for k in 0..i {
            c = c * (n - k) as f64 / (k + 1) as f64;
        }
        c * t.powi(i as i32) * (1.0 - t).powi((n - i) as i32)
    };
    let mut total = 0.0;
    for parent in &body.parents {
        for cell in parent.extract_bezier().unwrap() {
            let [p, q, r] = cell.block.degrees;
            let c = &cell.block.controls;
            let eval = |u: f64, v: f64, w: f64| {
                let mut h = [0.0; 4];
                for i in 0..=p {
                    for j in 0..=q {
                        for k in 0..=r {
                            let b = bern(p, i, u) * bern(q, j, v) * bern(r, k, w);
                            let x = c[(i * (q + 1) + j) * (r + 1) + k];
                            for m in 0..4 {
                                h[m] += b * x[m] as f64;
                            }
                        }
                    }
                }
                [h[0] / h[3], h[1] / h[3], h[2] / h[3]]
            };
            let e = 1e-7;
            let (su, sv, sw) = (2usize, 2usize, 8usize);
            for (gu0, wu) in (0..su).flat_map(|k| {
                gauss
                    .iter()
                    .map(move |&(g, w)| ((k as f64 + (g + 1.0) / 2.0) / su as f64, w / su as f64))
            }) {
                for (gv0, wv) in (0..sv).flat_map(|k| {
                    gauss.iter().map(move |&(g, w)| {
                        ((k as f64 + (g + 1.0) / 2.0) / sv as f64, w / sv as f64)
                    })
                }) {
                    for (gw0, ww) in (0..sw).flat_map(|k| {
                        gauss.iter().map(move |&(g, w)| {
                            ((k as f64 + (g + 1.0) / 2.0) / sw as f64, w / sw as f64)
                        })
                    }) {
                        let (u, v, w) = (gu0, gv0, gw0);
                        let d = |a: [f64; 3], b: [f64; 3]| {
                            [
                                (a[0] - b[0]) / (2.0 * e),
                                (a[1] - b[1]) / (2.0 * e),
                                (a[2] - b[2]) / (2.0 * e),
                            ]
                        };
                        let du = d(eval(u + e, v, w), eval(u - e, v, w));
                        let dv = d(eval(u, v + e, w), eval(u, v - e, w));
                        let dw = d(eval(u, v, w + e), eval(u, v, w - e));
                        let det = du[0] * (dv[1] * dw[2] - dv[2] * dw[1])
                            - du[1] * (dv[0] * dw[2] - dv[2] * dw[0])
                            + du[2] * (dv[0] * dw[1] - dv[1] * dw[0]);
                        total += det * wu * wv * ww / 8.0;
                    }
                }
            }
        }
    }
    total
}

#[test]
#[ignore = "diagnostic"]
fn print_cap_treatment_volumes() {
    use section_patches::CapTreatment;
    use solidcraft_trivariate::edge_ops::EdgeOperation;
    let recipe = corpus::recipe(&corpus::spec(3, SEED));
    let base = body_volume(&section_patches::native_body(&recipe).unwrap());
    println!("base {base}");
    for (name, operation) in [
        (
            "fillet r1",
            EdgeOperation::Fillet {
                radius_mm: measure(1, 1),
            },
        ),
        (
            "chamfer 1",
            EdgeOperation::Chamfer {
                setback_first_mm: measure(1, 1),
                setback_second_mm: measure(1, 1),
            },
        ),
    ] {
        for upper in [true, false] {
            let cap = CapTreatment {
                contour: "gen03-outline".into(),
                upper,
                operation,
            };
            match section_patches::native_body_capped(&recipe, &[cap]) {
                Ok(body) => {
                    body.validate_structure().unwrap();
                    println!(
                        "{name} upper {upper}: removed {}",
                        base - body_volume(&body)
                    );
                }
                Err(e) => println!("{name} upper {upper}: {e}"),
            }
        }
    }
}

/// Removed volume of a cap treatment of a whole contour, from the mitered
/// offset area `A(d) = A - P d + S d^2` (`S` = sum of cot(alpha/2) over
/// sharp vertices plus half the turning of the arcs): chamfer `a x a`:
/// `P a^2 / 2 - S a^3 / 3`; fillet `r`: `P r^2 (1 - pi/4) - S r^3 (5/3 - pi/2)`.
fn offset_oracle(perimeter: f64, s: f64, operation: &str, a: f64) -> f64 {
    use std::f64::consts::PI;
    match operation {
        "chamfer" => perimeter * a * a / 2.0 - s * a.powi(3) / 3.0,
        _ => perimeter * a * a * (1.0 - PI / 4.0) - s * a.powi(3) * (5.0 / 3.0 - PI / 2.0),
    }
}

fn cap(
    contour: &str,
    upper: bool,
    operation: &str,
    n: i128,
    d: i128,
) -> section_patches::CapTreatment {
    use solidcraft_trivariate::edge_ops::EdgeOperation;
    section_patches::CapTreatment {
        contour: contour.into(),
        upper,
        operation: if operation == "chamfer" {
            EdgeOperation::Chamfer {
                setback_first_mm: measure(n, d),
                setback_second_mm: measure(n, d),
            }
        } else {
            EdgeOperation::Fillet {
                radius_mm: measure(n, d),
            }
        },
    }
}

/// Cap treatments of a whole contour remove the offset volume, on both caps,
/// on sharp outlines (mitered vertices, reentrant included) and on outlines
/// with a rounded vertical edge (toroidal blend); both bodies are valid.
#[test]
fn cap_treatments_remove_the_offset_volume() {
    use std::f64::consts::PI;
    let recipe = corpus::recipe(&corpus::spec(3, SEED));
    let base = body_volume(&section_patches::native_body(&recipe).unwrap());
    // L outline: perimeter 152, five convex and one reentrant vertex.
    for (operation, size) in [("chamfer", 1.0), ("fillet", 1.0), ("fillet", 2.0)] {
        for upper in [true, false] {
            let body = section_patches::native_body_capped(
                &recipe,
                &[cap("gen03-outline", upper, operation, size as i128, 1)],
            )
            .unwrap();
            body.validate_structure().unwrap();
            let removed = base - body_volume(&body);
            let expected = offset_oracle(152.0, 4.0, operation, size);
            assert!(
                (removed - expected).abs() < 1e-5,
                "{operation} {size} {upper}: {removed} vs {expected}"
            );
        }
    }
    // A vertical fillet r = 1 at the convex corner (40, 14), then the cap.
    let treated = section_patches::treat_vertex(
        &recipe,
        &section_patches::VertexTreatment {
            contour: "gen03-outline",
            first: "gen03-outline-1",
            second: "gen03-outline-2",
            operation: solidcraft_trivariate::edge_ops::EdgeOperation::Fillet {
                radius_mm: measure(1, 1),
            },
        },
    )
    .unwrap();
    let base = body_volume(&section_patches::native_body(&treated).unwrap());
    let perimeter = 152.0 - 2.0 + PI / 2.0;
    let s = 3.0 + PI / 4.0;
    for operation in ["chamfer", "fillet"] {
        let body = section_patches::native_body_capped(
            &treated,
            &[cap("gen03-outline", true, operation, 1, 2)],
        )
        .unwrap();
        body.validate_structure().unwrap();
        let removed = base - body_volume(&body);
        let expected = offset_oracle(perimeter, s, operation, 0.5);
        assert!(
            (removed - expected).abs() < 1e-5,
            "{operation}: {removed} vs {expected}"
        );
    }
}

/// Cap treatments follow translations, quarter turns and rescaling.
#[test]
fn cap_treatments_follow_rigid_motions_and_rescaling() {
    let recipe = corpus::recipe(&corpus::spec(3, SEED));
    let removed = |r: &Json, k: i128| {
        let base = body_volume(&section_patches::native_body(r).unwrap());
        let body =
            section_patches::native_body_capped(r, &[cap("gen03-outline", true, "fillet", k, 1)])
                .unwrap();
        base - body_volume(&body)
    };
    let reference = removed(&recipe, 1);
    for (quarter, k, t) in [(1u8, 1i64, [3i64, -7i64]), (2, 2, [0, 0]), (3, 2, [5, 5])] {
        let v = removed(&moved(&recipe, quarter, k, t), k as i128);
        let scale = (k as f64).powi(3);
        assert!(
            (v - reference * scale).abs() < 1e-4 * scale,
            "q{quarter} k{k}: {v} vs {}",
            reference * scale
        );
    }
}

/// Refusals: a spline contour (no rational offset), an edge without a
/// rational unit normal, a size beyond the height.
#[test]
fn cap_treatments_refuse_what_they_cannot_construct() {
    let triangle = solidcraft_trivariate::json::parse(
        r#"{"base_operation_id":"t","family":"sketch_layers_v2","height_mm":6,"operations":[],"outer":{"id":"tri","entity_ids":["a","b","c"],"vertices":[[0,0],[10,0],[0,7]]}}"#,
    )
    .unwrap();
    assert_eq!(
        section_patches::native_body_capped(&triangle, &[cap("tri", true, "chamfer", 1, 1)]).err(),
        Some("cap_treatment_irrational_edge_normal")
    );
    let recipe = corpus::recipe(&corpus::spec(3, SEED));
    assert_eq!(
        section_patches::native_body_capped(&recipe, &[cap("gen03-outline", true, "fillet", 6, 1)])
            .err(),
        Some("cap_treatment_exceeds_height")
    );
    let h = |x: f64, y: f64| [x, y, 1.0];
    let line = |a: [f64; 2], b: [f64; 2]| vec![h(a[0], a[1]), h(b[0], b[1])];
    let mut spans = vec![
        line([0.0, 0.0], [30.0, 0.0]),
        line([30.0, 0.0], [30.0, 20.0]),
        line([30.0, 20.0], [0.0, 20.0]),
        line([0.0, 20.0], [0.0, 0.0]),
    ];
    let mut ids: Vec<String> = ["l1", "l2", "l3", "l4"].map(String::from).to_vec();
    let p = [[15.0, 16.0], [9.803847577, 7.0], [20.196152423, 7.0]];
    let t = [[-13.856, 0.0], [6.928, -12.0], [6.928, 12.0]];
    for k in 0..3 {
        let (a, b) = (p[k], p[(k + 1) % 3]);
        let (ta, tb) = (t[k], t[(k + 1) % 3]);
        spans.push(vec![
            h(a[0], a[1]),
            h(a[0] + ta[0] / 3.0, a[1] + ta[1] / 3.0),
            h(b[0] - tb[0] / 3.0, b[1] - tb[1] / 3.0),
            h(b[0], b[1]),
        ]);
        ids.push("s".into());
    }
    let sketch = section_patches::section_recipe_from_spans(&spans, &ids, 8.0, "sk").unwrap();
    // The straight outline of the same sketch is treatable.
    section_patches::native_body_capped(&sketch, &[cap("sk-outline", true, "fillet", 1, 1)])
        .unwrap();
}

/// A convex spline hole (three cubic spans close to a circle of radius 6):
/// its cap fillet is a certified approximation; the removed volume matches
/// Steiner's formula `A(d) = A + P d + pi d^2` integrated over the profile,
/// `P r^2 (1 - pi/4) + pi r^3 (5/3 - pi/2)`, with the spline's perimeter.
/// Rectangle 30 x 20 with a convex spline hole (three cubic spans close to
/// a circle of radius 6), height 8; the spline's perimeter (sampled).
fn spline_hole_sketch() -> (Json, f64) {
    let h = |x: f64, y: f64| [x, y, 1.0];
    let line = |a: [f64; 2], b: [f64; 2]| vec![h(a[0], a[1]), h(b[0], b[1])];
    let mut spans = vec![
        line([0.0, 0.0], [30.0, 0.0]),
        line([30.0, 0.0], [30.0, 20.0]),
        line([30.0, 20.0], [0.0, 20.0]),
        line([0.0, 20.0], [0.0, 0.0]),
    ];
    let mut ids: Vec<String> = ["l1", "l2", "l3", "l4"].map(String::from).to_vec();
    let p = [[15.0, 16.0], [9.803847577, 7.0], [20.196152423, 7.0]];
    let t = [[-13.856, 0.0], [6.928, -12.0], [6.928, 12.0]];
    let mut perimeter = 0.0;
    for k in 0..3 {
        let (a, b) = (p[k], p[(k + 1) % 3]);
        let (ta, tb) = (t[k], t[(k + 1) % 3]);
        let c = [
            a,
            [a[0] + ta[0] / 3.0, a[1] + ta[1] / 3.0],
            [b[0] - tb[0] / 3.0, b[1] - tb[1] / 3.0],
            b,
        ];
        let point = |s: f64| {
            let w = [
                (1.0 - s).powi(3),
                3.0 * s * (1.0 - s).powi(2),
                3.0 * s * s * (1.0 - s),
                s.powi(3),
            ];
            [0, 1].map(|k| (0..4).map(|i| w[i] * c[i][k]).sum::<f64>())
        };
        let n = 20000;
        for i in 0..n {
            let (u, v) = (point(i as f64 / n as f64), point((i + 1) as f64 / n as f64));
            perimeter += (v[0] - u[0]).hypot(v[1] - u[1]);
        }
        spans.push(c.iter().map(|q| h(q[0], q[1])).collect());
        ids.push("s".into());
    }
    let sketch = section_patches::section_recipe_from_spans(&spans, &ids, 8.0, "sk").unwrap();
    (sketch, perimeter)
}

#[test]
fn spline_cap_contours_are_certified_approximations() {
    use std::f64::consts::PI;
    let (sketch, perimeter) = spline_hole_sketch();
    let base = body_volume(&section_patches::native_body(&sketch).unwrap());
    let body =
        section_patches::native_body_capped(&sketch, &[cap("sk-hole1", true, "fillet", 1, 1)])
            .unwrap();
    body.validate_structure().unwrap();
    let removed = base - body_volume(&body);
    let expected = perimeter * (1.0 - PI / 4.0) + PI * (5.0 / 3.0 - PI / 2.0);
    assert!((removed - expected).abs() < 1e-3, "{removed} vs {expected}");
    let mut approximate_regions = 0;
    for region in &body.boundary_regions {
        let role = region.lineage.field("role").unwrap().text().unwrap();
        let approximated = region.metadata.field("offset_approximation").is_ok();
        assert_eq!(approximated, role == "cap_fillet");
        approximate_regions += usize::from(approximated);
    }
    assert!(approximate_regions > 0);
}
/// Cap treatments in the history: save and reopen, replace, remove; host
/// face pairs of a cap edge resolve to the contour and cap side.
#[test]
fn histories_carry_cap_treatments() {
    use section_patches::SectionHistory;
    let recipe = corpus::recipe(&corpus::spec(3, SEED));
    let mut history = SectionHistory::new(recipe).unwrap();
    let plain = body_volume(&history.body().unwrap());
    history
        .treat_cap(cap("gen03-outline", true, "fillet", 1, 1))
        .unwrap();
    let saved = history.to_json().to_string();
    let reopened =
        SectionHistory::from_json(&solidcraft_trivariate::json::parse(&saved).unwrap()).unwrap();
    assert_eq!(reopened, history);
    let resolver = history.pick_resolver().unwrap();
    let n = history
        .body()
        .unwrap()
        .export_step_split_edges()
        .unwrap()
        .matches("ADVANCED_FACE(")
        .count();
    let mut entities = std::collections::BTreeSet::new();
    for i in 0..n {
        for j in 0..n {
            if let Ok(pick) = resolver.resolve_cap([i, j]) {
                assert_eq!(pick.contour, "gen03-outline");
                if pick.upper {
                    entities.insert(pick.entity);
                }
            }
        }
    }
    assert_eq!(
        entities.len(),
        resolver.contour_entities("gen03-outline").len()
    );
    // Replace by a chamfer, then remove.
    history
        .treat_cap(cap("gen03-outline", true, "chamfer", 1, 1))
        .unwrap();
    assert_eq!(history.caps().len(), 1);
    let removed = plain - body_volume(&history.body().unwrap());
    assert!((removed - offset_oracle(152.0, 4.0, "chamfer", 1.0)).abs() < 1e-5);
    history.remove_cap("gen03-outline", true).unwrap();
    assert!((body_volume(&history.body().unwrap()) - plain).abs() < 1e-6);
}

#[test]
#[ignore = "diagnostic"]
fn print_history_cap() {
    let path = std::env::var("PATCH_HISTORY").unwrap();
    let json = solidcraft_trivariate::json::parse(&std::fs::read_to_string(path).unwrap()).unwrap();
    let mut history = section_patches::SectionHistory::from_json(&json).unwrap();
    let contour = std::env::var("PATCH_CONTOUR").unwrap();
    println!(
        "{:?}",
        history.treat_cap(cap(&contour, true, "fillet", 1, 1))
    );
}

/// Embedded cap treatments keep the parents of the body: same parent ids
/// before and after; parents away from the contour keep their geometry
/// (only refined in w), the treated wall is split into the wall and the
/// treatment surface.
#[test]
fn cap_treatments_edit_the_existing_parents() {
    let recipe = corpus::recipe(&corpus::spec(17, SEED));
    let plain = section_patches::native_body(&recipe).unwrap();
    for (contour, upper) in [("gen17-outline", true), ("gen17-outline", false)] {
        let treated =
            section_patches::native_body_capped(&recipe, &[cap(contour, upper, "fillet", 1, 1)])
                .unwrap();
        treated.validate_structure().unwrap();
        let ids = |b: &solidcraft_trivariate::nurbs_body::NurbsBody| {
            b.parents.iter().map(|p| p.id.clone()).collect::<Vec<_>>()
        };
        assert_eq!(ids(&treated), ids(&plain));
        let roles: Vec<String> = treated
            .boundary_regions
            .iter()
            .filter_map(|r| r.lineage.field("role").ok()?.text().ok().map(str::to_owned))
            .collect();
        assert!(roles.iter().any(|r| r == "cap_fillet"));
        assert!(roles.iter().any(|r| r == "lateral"));
    }
}

#[test]
#[ignore = "diagnostic"]
fn print_embedded_cap_steps() {
    use section_patches::SectionHistory;
    let path = std::env::var("PATCH_HISTORY").unwrap();
    let json = solidcraft_trivariate::json::parse(&std::fs::read_to_string(path).unwrap()).unwrap();
    let mut history = SectionHistory::from_json(&json).unwrap();
    let stats = |b: &solidcraft_trivariate::nurbs_body::NurbsBody| {
        let spans: usize = b
            .parents
            .iter()
            .map(|p| p.extract_bezier().unwrap().len())
            .sum();
        let controls: usize = b.parents.iter().map(|p| p.controls.len()).sum();
        (b.parents.len(), spans, controls)
    };
    let mut previous = history.body().unwrap();
    let base_volume = body_volume(&previous);
    println!(
        "plain: parents/spans/controls {:?} volume {base_volume:.6}",
        stats(&previous)
    );
    let steps: Vec<(&str, section_patches::CapTreatment)> = vec![
        (
            "fillet r1 hole top",
            cap("sketch3-hole1", true, "fillet", 1, 1),
        ),
        ("replace r2", cap("sketch3-hole1", true, "fillet", 2, 1)),
        (
            "chamfer 1 outline bottom",
            cap("sketch3-outline", false, "chamfer", 1, 1),
        ),
    ];
    for (name, c) in steps {
        history.treat_cap(c).unwrap();
        let body = history.body().unwrap();
        let changed: Vec<String> = body
            .parents
            .iter()
            .zip(&previous.parents)
            .filter(|(a, b)| a != b)
            .map(|(a, _)| format!("{}(deg {:?} shape {:?})", a.id, a.degrees, a.shape))
            .collect();
        let same_ids = body
            .parents
            .iter()
            .map(|p| &p.id)
            .eq(previous.parents.iter().map(|p| &p.id));
        println!(
            "{name}: parents/spans/controls {:?} same ids {same_ids} changed {} {:?} volume {:.6}",
            stats(&body),
            changed.len(),
            changed,
            body_volume(&body)
        );
        previous = body;
    }
    let saved = history.to_json().to_string();
    let reopened =
        SectionHistory::from_json(&solidcraft_trivariate::json::parse(&saved).unwrap()).unwrap();
    println!("reopen: same body {}", reopened.body().unwrap() == previous);
}

/// Disjoint treatments of the two ends of one layer share its parents.
/// The middle retains the original map, including its parametrization.
#[test]
fn opposite_cap_treatments_keep_parents_and_the_middle_map() {
    use solidcraft_trivariate::constraint_system::Ratio;
    let recipe = corpus::recipe(&corpus::spec(3, SEED));
    for (quarter, scale, shift) in [(0, 1, [0, 0]), (1, 2, [7, -5])] {
        let height = recipe.field("height_mm").unwrap().number::<i64>().unwrap();
        let mut recipe = moved(&recipe, quarter, scale, shift);
        if let Json::Object(fields) = &mut recipe {
            fields.insert(
                "height_mm".into(),
                Json::Number((height * scale).to_string()),
            );
        }
        let plain = section_patches::native_body(&recipe).unwrap();
        let original_volume = body_volume(&plain);
        for (lower, upper) in [
            ("chamfer", "fillet"),
            ("fillet", "chamfer"),
            ("fillet", "fillet"),
        ] {
            let caps = [
                cap("gen03-outline", false, lower, scale as i128, 1),
                cap("gen03-outline", true, upper, scale as i128, 1),
            ];
            let body = section_patches::native_body_capped(&recipe, &caps).unwrap();
            body.validate_structure().unwrap();
            assert_eq!(body.parents.len(), plain.parents.len());
            for (original, edited) in plain.parents.iter().zip(&body.parents) {
                assert_eq!(original.id, edited.id);
                for (u, v, w) in [(1, 2, 2), (2, 3, 3), (3, 1, 4)] {
                    let at = [
                        Ratio::new(u, 4).unwrap(),
                        Ratio::new(v, 4).unwrap(),
                        Ratio::new(w, 6).unwrap(),
                    ];
                    assert_eq!(original.evaluate(at).unwrap(), edited.evaluate(at).unwrap());
                }
            }
            let expected = (offset_oracle(152.0, 4.0, lower, 1.0)
                + offset_oracle(152.0, 4.0, upper, 1.0))
                * (scale as f64).powi(3);
            assert!((original_volume - body_volume(&body) - expected).abs() < 1e-4);
            let reversed = [caps[1].clone(), caps[0].clone()];
            assert_eq!(
                body,
                section_patches::native_body_capped(&recipe, &reversed).unwrap()
            );
        }
    }
}

/// A lower fillet must not reparameterize the untouched extrusion above it.
#[test]
fn lower_cap_fillet_keeps_the_untreated_height_map() {
    use solidcraft_trivariate::constraint_system::Ratio;
    let recipe = corpus::recipe(&corpus::spec(3, SEED));
    let plain = section_patches::native_body(&recipe).unwrap();
    let body = section_patches::native_body_capped(
        &recipe,
        &[cap("gen03-outline", false, "fillet", 1, 1)],
    )
    .unwrap();
    for (original, edited) in plain.parents.iter().zip(&body.parents) {
        let at = [
            Ratio::new(1, 3).unwrap(),
            Ratio::new(2, 5).unwrap(),
            Ratio::new(1, 2).unwrap(),
        ];
        assert_eq!(original.evaluate(at).unwrap(), edited.evaluate(at).unwrap());
    }
}

#[test]
fn opposite_cap_history_replays_and_refuses_overlap_atomically() {
    use section_patches::SectionHistory;
    let mut history = SectionHistory::new(corpus::recipe(&corpus::spec(3, SEED))).unwrap();
    history
        .treat_cap(cap("gen03-outline", true, "fillet", 1, 1))
        .unwrap();
    history
        .treat_cap(cap("gen03-outline", false, "chamfer", 1, 1))
        .unwrap();
    history
        .treat_cap(cap("gen03-outline", true, "fillet", 2, 1))
        .unwrap();
    let saved = history.to_json();
    let reopened = SectionHistory::from_json(&saved).unwrap();
    assert_eq!(history.body().unwrap(), reopened.body().unwrap());
    assert_eq!(
        history.treat_cap(cap("gen03-outline", false, "chamfer", 5, 1)),
        Err("cap_treatment_layers_overlap")
    );
    assert_eq!(history.to_json(), saved);
    history.remove_cap("gen03-outline", false).unwrap();
    assert_eq!(history.caps().len(), 1);
}

#[test]
fn cap_spans_cover_a_layer_or_meet_without_a_middle() {
    use solidcraft_trivariate::constraint_system::Ratio;
    let mut spec = corpus::spec(3, SEED);
    for touching in [false, true] {
        spec.height = if touching { 2 } else { 6 };
        spec.pocket = (!touching).then_some(1);
        let recipe = corpus::recipe(&spec);
        let plain = section_patches::native_body(&recipe).unwrap();
        let mut caps = vec![cap("gen03-outline", true, "fillet", 1, 1)];
        if touching {
            caps.push(cap("gen03-outline", false, "fillet", 1, 1));
        }
        let body = section_patches::native_body_capped(&recipe, &caps).unwrap();
        body.validate_structure().unwrap();
        assert_eq!(body.parents.len(), plain.parents.len());
        for (original, edited) in plain.parents.iter().zip(&body.parents) {
            assert_eq!(original.id, edited.id);
            if touching {
                let at = [
                    Ratio::new(1, 3).unwrap(),
                    Ratio::new(2, 5).unwrap(),
                    Ratio::new(1, 2).unwrap(),
                ];
                assert_eq!(
                    original.evaluate(at).unwrap().point,
                    edited.evaluate(at).unwrap().point
                );
            }
        }
        let expected = caps.len() as f64 * offset_oracle(152.0, 4.0, "fillet", 1.0);
        assert!((body_volume(&plain) - body_volume(&body) - expected).abs() < 1e-5);
    }
}

fn two_square_holes(quarter: u8, k: i64, t: [i64; 2]) -> Json {
    let recipe = corpus::recipe(&corpus::Spec {
        id: "locality-two-square-holes".into(),
        outline: corpus::Outline::Rectangle,
        unit: 1,
        height: 8,
        holes: vec![corpus::Hole::Square, corpus::Hole::Square],
        pocket: None,
    });
    moved(&recipe, quarter, k, t)
}

fn wall_feature(
    body: &solidcraft_trivariate::nurbs_body::NurbsBody,
    operation: &str,
) -> (String, std::collections::BTreeSet<String>) {
    let walls: Vec<_> = body
        .boundary_regions
        .iter()
        .filter(|r| r.lineage.field("operation_id").and_then(|v| v.text()).ok() == Some(operation))
        .collect();
    (
        walls[0].feature.clone(),
        walls.iter().map(|r| r.region.parent_id.clone()).collect(),
    )
}

/// Embedded cap fillet on a native body loaded through the codec: the
/// editor receives only the body; parents outside the support (including a
/// pre-refined one) are returned byte-identical; the exact interface
/// comparator accepts the body; the removed volume matches the mitered
/// offset oracle; a refused request leaves the input unchanged; rotated,
/// translated and rescaled poses agree.
#[test]
fn native_cap_edits_keep_parents_outside_the_support() {
    use section_patches::{edit_cap, NativeCapSelection};
    use solidcraft_trivariate::nurbs_body::NurbsBody;
    use std::f64::consts::PI;
    for (quarter, k, t) in [
        (0u8, 1i64, [0i64, 0i64]),
        (1, 1, [7, -3]),
        (2, 2, [0, 5]),
        (3, 1, [-4, -4]),
    ] {
        let recipe = two_square_holes(quarter, k, t);
        let built = section_patches::native_body(&recipe).unwrap();
        let mut loaded = NurbsBody::from_json(&built.to_json()).unwrap();
        let (feature, _) = wall_feature(&loaded, "hole0-op");
        let (_, other_ring) = wall_feature(&loaded, "hole1-op");
        // Exact refinement of a parent of the other hole (same geometry).
        let refined = loaded
            .parents
            .iter()
            .position(|p| other_ring.contains(&p.id))
            .unwrap();
        let half = solidcraft_trivariate::constraint_system::Ratio::new(1, 3).unwrap();
        let degree = loaded.parents[refined].degrees[0];
        loaded.parents[refined] = loaded.parents[refined]
            .insert_knot(0, half, degree)
            .unwrap();
        loaded.validate_structure().unwrap();
        let before = loaded.clone();
        let base = body_volume(&loaded);
        // Hole side length from the recipe polygon.
        let hole = recipe.field("operations").unwrap().items().unwrap()[0].clone();
        let v = hole.field("vertices").unwrap().items().unwrap();
        let p = |i: usize| -> [f64; 2] {
            let c = v[i].items().unwrap();
            [c[0].number::<f64>().unwrap(), c[1].number::<f64>().unwrap()]
        };
        let side = ((p(1)[0] - p(0)[0]).powi(2) + (p(1)[1] - p(0)[1]).powi(2)).sqrt();
        for (operation, upper) in [("fillet", true), ("chamfer", true), ("fillet", false)] {
            let size = k as i128;
            let op = cap("x", upper, operation, size, 1).operation;
            let edit = edit_cap(
                &loaded,
                &NativeCapSelection {
                    wall_feature: feature.clone(),
                    upper,
                },
                op,
            )
            .unwrap_or_else(|e| panic!("q{quarter} {operation} {upper}: {e}"));
            assert_eq!(loaded, before, "the input is unchanged");
            for (a, b) in edit.body.parents.iter().zip(&loaded.parents) {
                if !edit.changed.contains(&a.id) {
                    assert_eq!(a, b, "{} must be untouched", a.id);
                }
            }
            assert!(
                !edit.changed.iter().any(|id| other_ring.contains(id)),
                "other hole untouched"
            );
            assert_eq!(
                edit.body.parents[refined], loaded.parents[refined],
                "refinement survives"
            );
            assert!(edit.protected_interfaces > 0);
            let r = size as f64;
            let perimeter = 4.0 * side;
            let expected = if operation == "chamfer" {
                perimeter * r * r / 2.0 + 4.0 * r.powi(3) / 3.0
            } else {
                perimeter * r * r * (1.0 - PI / 4.0) + 4.0 * r.powi(3) * (5.0 / 3.0 - PI / 2.0)
            };
            let removed = base - body_volume(&edit.body);
            assert!(
                (removed - expected).abs() < 1e-5 * k.pow(3) as f64,
                "q{quarter} {operation} {upper}: {removed} vs {expected}"
            );
        }
        // A refused request (beyond the height) leaves the input unchanged.
        let op = cap("x", true, "fillet", 100, 1).operation;
        assert!(edit_cap(
            &loaded,
            &NativeCapSelection {
                wall_feature: feature.clone(),
                upper: true
            },
            op
        )
        .is_err());
        assert_eq!(loaded, before);
    }
}

/// Embedded cap treatments of a rational circular hole (non-uniform planar
/// weights) on a native body: the editor reads the arcs from the parents'
/// own controls, offsets them concentrically (exact, same degree and
/// weights), leaves the square hole's parents byte-identical, and removes
/// the Pappus volume `2 pi (R A + M)` of the profile (area `A`, first
/// moment `M` about the wall). Quarter turns, translations and a rescaling.
#[test]
fn native_cap_edits_offset_circular_arcs_exactly() {
    use section_patches::{edit_cap, NativeCapSelection};
    use solidcraft_trivariate::nurbs_body::NurbsBody;
    use std::f64::consts::PI;
    let recipe = corpus::recipe(&corpus::Spec {
        id: "native-circle".into(),
        outline: corpus::Outline::Rectangle,
        unit: 1,
        height: 8,
        holes: vec![corpus::Hole::Circle, corpus::Hole::Square],
        pocket: None,
    });
    for (quarter, k, t) in [
        (0u8, 1i64, [0i64, 0i64]),
        (1, 1, [7, -3]),
        (2, 2, [0, 5]),
        (3, 1, [-4, -4]),
    ] {
        let recipe = moved(&recipe, quarter, k, t);
        let loaded =
            NurbsBody::from_json(&section_patches::native_body(&recipe).unwrap().to_json())
                .unwrap();
        let before = loaded.clone();
        let (feature, ring) = wall_feature(&loaded, "hole0-op");
        let (_, other_ring) = wall_feature(&loaded, "hole1-op");
        let weights: std::collections::BTreeSet<i64> = loaded
            .parents
            .iter()
            .filter(|p| ring.contains(&p.id))
            .flat_map(|p| p.controls.iter().map(|c| c[3]))
            .collect();
        assert!(weights.len() > 1, "the arcs carry non-uniform weights");
        let base = body_volume(&loaded);
        let radius = 3.0 * k as f64;
        for (operation, upper) in [("fillet", true), ("chamfer", true), ("fillet", false)] {
            let op = cap("x", upper, operation, k as i128, 1).operation;
            let edit = edit_cap(
                &loaded,
                &NativeCapSelection {
                    wall_feature: feature.clone(),
                    upper,
                },
                op,
            )
            .unwrap_or_else(|e| panic!("q{quarter} {operation} {upper}: {e}"));
            assert_eq!(loaded, before, "the input is unchanged");
            for (a, b) in edit.body.parents.iter().zip(&loaded.parents) {
                if !edit.changed.contains(&a.id) {
                    assert_eq!(a, b, "{} must be untouched", a.id);
                }
            }
            assert!(!edit.changed.iter().any(|id| other_ring.contains(id)));
            assert!(edit.changed.iter().any(|id| ring.contains(id)));
            assert!(edit.protected_interfaces > 0 && edit.certified_cells > 0);
            let r = k as f64;
            let (area, moment) = if operation == "chamfer" {
                (r * r / 2.0, r.powi(3) / 6.0)
            } else {
                (r * r * (1.0 - PI / 4.0), r.powi(3) * (5.0 / 6.0 - PI / 4.0))
            };
            let expected = 2.0 * PI * (radius * area + moment);
            let removed = base - body_volume(&edit.body);
            assert!(
                (removed - expected).abs() < 1e-6 * k.pow(3) as f64 * expected.max(1.0),
                "q{quarter} {operation} {upper}: {removed} vs {expected}"
            );
            // Exact concentric offset: at the cap, every control of a wall
            // side is the original control scaled by (R + r) / R about the
            // centre (same weights up to the profile gauge).
            if operation == "fillet" && upper {
                let (a, b) = [(1, 0), (0, 1), (-1, 0), (0, -1)][quarter as usize];
                let centre = [k * (9 * a - 10 * b + t[0]), k * (9 * b + 10 * a + t[1])];
                let (ratio_n, ratio_d) = (3 + 1, 3);
                let mut checked = 0;
                for region in loaded
                    .boundary_regions
                    .iter()
                    .filter(|r| r.feature == feature)
                {
                    let id = &region.region.parent_id;
                    let new = edit.body.parents.iter().find(|p| &p.id == id).unwrap();
                    // The edit may elevate u, v exactly: compare on the same
                    // representation.
                    let mut old = loaded.parents.iter().find(|p| &p.id == id).unwrap().clone();
                    for axis in 0..2 {
                        if old.degrees[axis] < new.degrees[axis] {
                            old = old.elevate_degree(axis, new.degrees[axis]).unwrap();
                        }
                    }
                    let axis = region.region.axis;
                    let fixed = if region.region.upper {
                        old.shape[axis] - 1
                    } else {
                        0
                    };
                    for m in 0..old.shape[1 - axis] {
                        let (i, j) = if axis == 0 { (fixed, m) } else { (m, fixed) };
                        let o =
                            old.controls[(i * old.shape[1] + j) * old.shape[2] + old.shape[2] - 1];
                        let n =
                            new.controls[(i * new.shape[1] + j) * new.shape[2] + new.shape[2] - 1];
                        for c in 0..2 {
                            // n/nw = centre + ratio (o/ow - centre), cross-multiplied.
                            let lhs = (n[c] as i128 - centre[c] as i128 * n[3] as i128)
                                * ratio_d as i128
                                * o[3] as i128;
                            let rhs = (o[c] as i128 - centre[c] as i128 * o[3] as i128)
                                * ratio_n as i128
                                * n[3] as i128;
                            assert_eq!(lhs, rhs, "q{quarter}: control ({i},{j}) not concentric");
                        }
                        checked += 1;
                    }
                }
                assert!(checked > 0);
            }
            // Composition: a second edit on the native result (other cap).
            if operation == "fillet" && upper {
                let stored = NurbsBody::from_json(&edit.body.to_json()).unwrap();
                let second = edit_cap(
                    &stored,
                    &NativeCapSelection {
                        wall_feature: feature.clone(),
                        upper: false,
                    },
                    cap("x", false, "chamfer", k as i128, 1).operation,
                )
                .unwrap_or_else(|e| panic!("q{quarter} composed: {e}"));
                let chamfer = 2.0 * PI * (radius * r * r / 2.0 + r.powi(3) / 6.0);
                let both = base - body_volume(&second.body);
                assert!(
                    (both - expected - chamfer).abs() < 1e-6 * k.pow(3) as f64 * both,
                    "q{quarter} composed: {both} vs {}",
                    expected + chamfer
                );
                for (a, b) in second.body.parents.iter().zip(&loaded.parents) {
                    if other_ring.contains(&a.id) {
                        assert_eq!(a, b);
                    }
                }
            }
        }
        // Near miss: a fillet beyond the height is refused, input kept.
        let op = cap("x", true, "fillet", 8 * k as i128, 1).operation;
        assert!(edit_cap(
            &loaded,
            &NativeCapSelection {
                wall_feature: feature.clone(),
                upper: true,
            },
            op,
        )
        .is_err());
        assert_eq!(loaded, before);
    }
}

/// Generated instances (AGENTS 2.4): every circular hole of the seeded
/// corpus (outlines, units, heights, pockets, neighbouring holes), top
/// fillet, top chamfer and bottom fillet of size one unit applied by
/// `edit_cap` to the native body alone; removed volume against Pappus.
#[test]
fn native_cap_edits_of_generated_circular_holes() {
    use section_patches::{edit_cap, NativeCapSelection};
    use solidcraft_trivariate::nurbs_body::NurbsBody;
    use std::f64::consts::PI;
    let (mut passed, mut failures) = (0, Vec::new());
    for case in 0..400 {
        if passed >= 60 {
            break;
        }
        let spec = corpus::spec(case, SEED);
        let circles: Vec<usize> = spec
            .holes
            .iter()
            .enumerate()
            .filter(|(_, h)| matches!(h, corpus::Hole::Circle))
            .map(|(i, _)| i)
            .collect();
        if circles.is_empty() {
            continue;
        }
        let recipe = corpus::recipe(&spec);
        let Ok(built) = section_patches::native_body(&recipe) else {
            continue;
        };
        let loaded = NurbsBody::from_json(&built.to_json()).unwrap();
        let base = body_volume(&loaded);
        let u = spec.unit as f64;
        for i in circles {
            let (feature, _) = wall_feature(&loaded, &format!("hole{i}-op"));
            for (operation, upper) in [("fillet", true), ("chamfer", true), ("fillet", false)] {
                let op = cap("x", upper, operation, spec.unit as i128, 1).operation;
                let selection = NativeCapSelection {
                    wall_feature: feature.clone(),
                    upper,
                };
                let edit = match edit_cap(&loaded, &selection, op) {
                    Ok(edit) => edit,
                    Err(e) => {
                        failures.push(format!("{} hole{i} {operation} {upper}: {e}", spec.id));
                        continue;
                    }
                };
                let (area, moment) = if operation == "chamfer" {
                    (u * u / 2.0, u.powi(3) / 6.0)
                } else {
                    (u * u * (1.0 - PI / 4.0), u.powi(3) * (5.0 / 6.0 - PI / 4.0))
                };
                let expected = 2.0 * PI * (3.0 * u * area + moment);
                let removed = base - body_volume(&edit.body);
                if (removed - expected).abs() > 1e-6 * expected.max(1.0) {
                    failures.push(format!(
                        "{} hole{i} {operation} {upper}: removed {removed} vs {expected}",
                        spec.id
                    ));
                    continue;
                }
                passed += 1;
            }
        }
    }
    assert!(failures.is_empty(), "{failures:#?}");
    assert!(passed >= 50, "only {passed} generated instances");
}

/// Embedded cap treatments of a polynomial spline hole (three cubic spans)
/// on a native body alone: the treated sides move along certified fitted
/// directions (`APPROX`, recorded on the treatment regions), the support
/// parents are elevated exactly where the fit needs it, a square hole's
/// parents stay byte-identical, the removed volume matches Steiner's formula
/// `P r^2 (1 - pi/4) + pi r^3 (5/3 - pi/2)` (fillet) or `P a^2/2 + pi a^3/3`
/// (chamfer) and the history path's body, a second edit composes on the
/// native result, and a refusal leaves the input unchanged. Quarter turns,
/// translations and a rescaling (the dyadic grid is preserved).
#[test]
fn native_cap_edits_offset_spline_holes_within_approx() {
    use section_patches::{edit_cap, NativeCapSelection};
    use solidcraft_trivariate::nurbs_body::NurbsBody;
    use std::f64::consts::PI;
    let p = [[15.0, 16.0], [9.803847577, 7.0], [20.196152423, 7.0]];
    let tangents = [[-13.856, 0.0], [6.928, -12.0], [6.928, 12.0]];
    for (quarter, k, t) in [
        (0usize, 1.0, [0.0, 0.0]),
        (1, 1.0, [7.0, -3.0]),
        (2, 2.0, [0.0, 5.0]),
        (3, 1.0, [-4.0, -4.0]),
    ] {
        let (a, b) = [(1.0, 0.0), (0.0, 1.0), (-1.0, 0.0), (0.0, -1.0)][quarter];
        let map = |q: [f64; 2]| {
            [
                k * (a * q[0] - b * q[1] + t[0]),
                k * (b * q[0] + a * q[1] + t[1]),
            ]
        };
        let h = |q: [f64; 2]| {
            let m = map(q);
            [m[0], m[1], 1.0]
        };
        let line = |x: [f64; 2], y: [f64; 2]| vec![h(x), h(y)];
        let polygon = |v: &[[f64; 2]]| -> Vec<Vec<[f64; 3]>> {
            (0..v.len())
                .map(|i| line(v[i], v[(i + 1) % v.len()]))
                .collect()
        };
        let mut spans = polygon(&[[0.0, 0.0], [50.0, 0.0], [50.0, 20.0], [0.0, 20.0]]);
        let mut ids: Vec<String> = ["l1", "l2", "l3", "l4"].map(String::from).to_vec();
        let mut perimeter = 0.0;
        for i in 0..3 {
            let (x, y) = (p[i], p[(i + 1) % 3]);
            let (tx, ty) = (tangents[i], tangents[(i + 1) % 3]);
            let c = [
                x,
                [x[0] + tx[0] / 3.0, x[1] + tx[1] / 3.0],
                [y[0] - ty[0] / 3.0, y[1] - ty[1] / 3.0],
                y,
            ];
            let point = |s: f64| {
                let w = [
                    (1.0 - s).powi(3),
                    3.0 * s * (1.0 - s).powi(2),
                    3.0 * s * s * (1.0 - s),
                    s.powi(3),
                ];
                [0, 1].map(|m| (0..4).map(|j| w[j] * c[j][m]).sum::<f64>())
            };
            let n = 20000;
            for j in 0..n {
                let (u, v) = (point(j as f64 / n as f64), point((j + 1) as f64 / n as f64));
                perimeter += k * (v[0] - u[0]).hypot(v[1] - u[1]);
            }
            spans.push(c.iter().map(|q| h(*q)).collect());
            ids.push("s".into());
        }
        for side in polygon(&[[30.0, 6.0], [30.0, 14.0], [40.0, 14.0], [40.0, 6.0]]) {
            spans.push(side);
            ids.push("q".into());
        }
        let sketch =
            section_patches::section_recipe_from_spans(&spans, &ids, 8.0 * k, "sk").unwrap();
        let loaded =
            NurbsBody::from_json(&section_patches::native_body(&sketch).unwrap().to_json())
                .unwrap();
        let before = loaded.clone();
        let base = body_volume(&loaded);
        let (feature, _) = wall_feature(&loaded, "sk-hole1-op");
        let (_, square) = wall_feature(&loaded, "sk-hole2-op");
        let r = k;
        for (operation, upper) in [("fillet", true), ("chamfer", true), ("fillet", false)] {
            let n = (k as i128) * 1;
            let op = cap("x", upper, operation, n, 1).operation;
            let selection = NativeCapSelection {
                wall_feature: feature.clone(),
                upper,
            };
            let edit = edit_cap(&loaded, &selection, op)
                .unwrap_or_else(|e| panic!("q{quarter} {operation} {upper}: {e}"));
            assert_eq!(loaded, before);
            assert!(
                !edit.changed.iter().any(|id| square.contains(id)),
                "q{quarter}"
            );
            for (x, y) in edit.body.parents.iter().zip(&loaded.parents) {
                if !edit.changed.contains(&x.id) {
                    assert_eq!(x, y);
                }
            }
            let approximated = edit
                .body
                .boundary_regions
                .iter()
                .filter(|reg| reg.metadata.field("offset_approximation").is_ok())
                .count();
            assert!(approximated > 0, "q{quarter}: approximation not recorded");
            let expected = if operation == "chamfer" {
                perimeter * r * r / 2.0 + PI * r.powi(3) / 3.0
            } else {
                perimeter * r * r * (1.0 - PI / 4.0) + PI * r.powi(3) * (5.0 / 3.0 - PI / 2.0)
            };
            // Certified bound: the treatment surface deviates from the ideal
            // offset by at most APPROX = 1e-3 mm over the treated wall area
            // (perimeter x height r).
            let bound = perimeter * r * 1e-3;
            let removed = base - body_volume(&edit.body);
            assert!(
                (removed - expected).abs() < bound,
                "q{quarter} {operation} {upper}: {removed} vs {expected}"
            );
            // The history path (planner) builds the same treatment.
            let history = section_patches::native_body_capped(
                &sketch,
                &[cap("sk-hole1", upper, operation, n, 1)],
            )
            .unwrap();
            let other = base - body_volume(&history);
            assert!(
                (removed - other).abs() < 2.0 * bound,
                "q{quarter} {operation} {upper}: native {removed} vs history {other}"
            );
            if operation == "fillet" && upper {
                let stored = NurbsBody::from_json(&edit.body.to_json()).unwrap();
                let second = edit_cap(
                    &stored,
                    &NativeCapSelection {
                        wall_feature: feature.clone(),
                        upper: false,
                    },
                    cap("x", false, "chamfer", n, 1).operation,
                )
                .unwrap_or_else(|e| panic!("q{quarter} composed: {e}"));
                let chamfer = perimeter * r * r / 2.0 + PI * r.powi(3) / 3.0;
                let both = base - body_volume(&second.body);
                assert!(
                    (both - expected - chamfer).abs() < 2.0 * bound,
                    "q{quarter} composed: {both} vs {}",
                    expected + chamfer
                );
            }
        }
        let op = cap("x", true, "fillet", 9 * k as i128, 1).operation;
        assert!(edit_cap(
            &loaded,
            &NativeCapSelection {
                wall_feature: feature.clone(),
                upper: true,
            },
            op,
        )
        .is_err());
        assert_eq!(loaded, before);
    }
}

/// Seeded convex closed G1 cubic spline holes in a 30 x 20 rectangle,
/// height 8: `(case, sketch, spline perimeter, size denominator)`.
fn generated_spline_holes() -> Vec<(usize, usize, Json, f64, i128)> {
    use std::f64::consts::PI;
    let mut state = SEED;
    let mut next = || {
        state = state
            .wrapping_mul(6364136223846793005)
            .wrapping_add(1442695040888963407);
        ((state >> 33) as f64) / ((1u64 << 31) as f64)
    };
    let mut out = Vec::new();
    for case in 0..24 {
        let n = 3 + (next() * 3.0) as usize;
        let (cx, cy, radius) = (
            15.0 + 2.0 * next() - 1.0,
            10.0 + 2.0 * next() - 1.0,
            4.5 + next(),
        );
        let mut nodes = Vec::new();
        for i in 0..n {
            let angle = 2.0 * PI * (i as f64 + 0.2 * (next() - 0.5)) / n as f64;
            let rho = radius * (1.0 + 0.06 * (next() - 0.5));
            nodes.push((angle, [cx + rho * angle.cos(), cy + rho * angle.sin()], rho));
        }
        let h = |q: [f64; 2]| [q[0], q[1], 1.0];
        let line = |a: [f64; 2], b: [f64; 2]| vec![h(a), h(b)];
        let mut spans = vec![
            line([0.0, 0.0], [30.0, 0.0]),
            line([30.0, 0.0], [30.0, 20.0]),
            line([30.0, 20.0], [0.0, 20.0]),
            line([0.0, 20.0], [0.0, 0.0]),
        ];
        let mut ids: Vec<String> = ["l1", "l2", "l3", "l4"].map(String::from).to_vec();
        let mut perimeter = 0.0;
        for i in 0..n {
            let (a0, pa, ra) = nodes[i];
            let (a1, pb, rb) = nodes[(i + 1) % n];
            let sweep = (a1 - a0).rem_euclid(2.0 * PI);
            let l = 4.0 / 3.0 * (sweep / 4.0).tan();
            let ta = [-a0.sin() * ra * l, a0.cos() * ra * l];
            let tb = [-a1.sin() * rb * l, a1.cos() * rb * l];
            let c = [
                pa,
                [pa[0] + ta[0], pa[1] + ta[1]],
                [pb[0] - tb[0], pb[1] - tb[1]],
                pb,
            ];
            let point = |s: f64| {
                let w = [
                    (1.0 - s).powi(3),
                    3.0 * s * (1.0 - s).powi(2),
                    3.0 * s * s * (1.0 - s),
                    s.powi(3),
                ];
                [0, 1].map(|m| (0..4).map(|j| w[j] * c[j][m]).sum::<f64>())
            };
            let steps = 4000;
            for j in 0..steps {
                let (u, v) = (
                    point(j as f64 / steps as f64),
                    point((j + 1) as f64 / steps as f64),
                );
                perimeter += (v[0] - u[0]).hypot(v[1] - u[1]);
            }
            spans.push(c.iter().map(|q| h(*q)).collect());
            ids.push("s".into());
        }
        let sketch = section_patches::section_recipe_from_spans(&spans, &ids, 8.0, "sk").unwrap();
        let d = 1 + (next() * 2.0) as i128;
        out.push((case, n, sketch, perimeter, d));
    }
    out
}

/// Generated spline holes (AGENTS 2.4): seeded convex closed G1 cubic
/// contours (3 to 5 spans, jittered node angles and radii) in a rectangle;
/// top fillet, top chamfer and bottom fillet (sizes 1/2 or 1) applied by
/// `edit_cap` to the native body alone; removed volume against Steiner's
/// formula within the certified bound (treated wall area x APPROX). A
/// native refusal is accepted only when the history path could not certify
/// the treatment on the base plan either (it needed another plan variant:
/// the base partition folds, see the plan-pinning blocker); such refusals
/// are counted and reported, never silently skipped.
#[test]
fn native_cap_edits_of_generated_spline_holes() {
    use section_patches::{edit_cap, NativeCapSelection};
    use solidcraft_trivariate::nurbs_body::NurbsBody;
    use std::f64::consts::PI;
    let (mut passed, mut failures, mut base_plan_refusals) = (0, Vec::new(), Vec::new());
    for (case, n, sketch, perimeter, d) in generated_spline_holes() {
        let built = match section_patches::native_body(&sketch) {
            Ok(b) => b,
            Err(e) => {
                failures.push(format!("case {case}: base {e}"));
                continue;
            }
        };
        let loaded = NurbsBody::from_json(&built.to_json()).unwrap();
        let base = body_volume(&loaded);
        let (feature, _) = wall_feature(&loaded, "sk-hole1-op");
        let r = 1.0 / d as f64;
        for (operation, upper) in [("fillet", true), ("chamfer", true), ("fillet", false)] {
            let op = cap("x", upper, operation, 1, d).operation;
            let selection = NativeCapSelection {
                wall_feature: feature.clone(),
                upper,
            };
            match edit_cap(&loaded, &selection, op) {
                Ok(edit) => {
                    let expected = if operation == "chamfer" {
                        perimeter * r * r / 2.0 + PI * r.powi(3) / 3.0
                    } else {
                        perimeter * r * r * (1.0 - PI / 4.0)
                            + PI * r.powi(3) * (5.0 / 3.0 - PI / 2.0)
                    };
                    let removed = base - body_volume(&edit.body);
                    if (removed - expected).abs() < perimeter * r * 1e-3 {
                        passed += 1;
                    } else {
                        failures.push(format!(
                            "case {case} n{n} {operation} {upper}: {removed} vs {expected}"
                        ));
                    }
                }
                Err(e) => {
                    let history = section_patches::native_body_capped_reported(
                        &sketch,
                        &[cap("sk-hole1", upper, operation, 1, d)],
                    )
                    .map(|c| (c.variant, c.on_base_plan));
                    let message = format!(
                        "case {case} n{n} {operation} {upper} r{r}: {e} (history: {history:?})"
                    );
                    if matches!(history, Ok((_, false)) | Err(_)) {
                        base_plan_refusals.push(message);
                    } else {
                        failures.push(message);
                    }
                }
            }
        }
    }
    assert!(failures.is_empty(), "{passed} passed; {failures:#?}");
    assert!(passed >= 50, "only {passed}");
    println!(
        "{passed} generated spline edits passed; {} refused where the history path also left the base plan: {base_plan_refusals:#?}",
        base_plan_refusals.len()
    );
}

/// Native composition (decision A): a top fillet and a bottom chamfer of a
/// circular hole and a top fillet of a square hole, each applied by
/// `edit_cap` to the previous native result; replacement and removal of an
/// earlier edit replay the later ones from the native state before it
/// (never the planner) and equal a fresh history of the resulting list; an
/// impossible replacement is refused atomically. Witness: a parent of a
/// third, untreated hole, exactly refined beforehand, stays byte-identical
/// through every transaction.
#[test]
fn native_histories_compose_replace_and_remove_edits() {
    use section_patches::{NativeCapSelection, NativeHistory};
    use solidcraft_trivariate::nurbs_body::NurbsBody;
    use std::f64::consts::PI;
    let recipe = corpus::recipe(&corpus::Spec {
        id: "native-history".into(),
        outline: corpus::Outline::Rectangle,
        unit: 1,
        height: 8,
        holes: vec![
            corpus::Hole::Circle,
            corpus::Hole::Square,
            corpus::Hole::Square,
        ],
        pocket: None,
    });
    let mut base =
        NurbsBody::from_json(&section_patches::native_body(&recipe).unwrap().to_json()).unwrap();
    let (circle, _) = wall_feature(&base, "hole0-op");
    let (square, square_ring) = wall_feature(&base, "hole1-op");
    let (_, witness_ring) = wall_feature(&base, "hole2-op");
    let witness = base
        .parents
        .iter()
        .position(|p| witness_ring.contains(&p.id) && !square_ring.contains(&p.id))
        .unwrap();
    let third = solidcraft_trivariate::constraint_system::Ratio::new(1, 3).unwrap();
    let degree = base.parents[witness].degrees[0];
    base.parents[witness] = base.parents[witness].insert_knot(0, third, degree).unwrap();
    let refined = base.parents[witness].clone();
    let volume0 = body_volume(&base);
    let select = |feature: &String, upper: bool| NativeCapSelection {
        wall_feature: feature.clone(),
        upper,
    };
    let op = |kind: &str, upper: bool, n: i128| cap("x", upper, kind, n, 1).operation;
    // Oracles: circle radius 3 (Pappus), square hole side 6 (mitered offset).
    let circle_cut = |kind: &str, r: f64| {
        let (area, moment) = if kind == "chamfer" {
            (r * r / 2.0, r.powi(3) / 6.0)
        } else {
            (r * r * (1.0 - PI / 4.0), r.powi(3) * (5.0 / 6.0 - PI / 4.0))
        };
        2.0 * PI * (3.0 * area + moment)
    };
    let square_fillet =
        |r: f64| 24.0 * r * r * (1.0 - PI / 4.0) + 4.0 * r.powi(3) * (5.0 / 3.0 - PI / 2.0);
    let check = |h: &NativeHistory, expected: f64, label: &str| {
        let removed = volume0 - body_volume(h.body());
        assert!(
            (removed - expected).abs() < 1e-6 * expected,
            "{label}: {removed} vs {expected}"
        );
        let w = h
            .body()
            .parents
            .iter()
            .find(|p| p.id == refined.id)
            .unwrap();
        assert_eq!(w, &refined, "{label}: witness parent changed");
        h.body().validate_structure().unwrap();
    };
    let mut history = NativeHistory::new(base.clone()).unwrap();
    history
        .push(select(&circle, true), op("fillet", true, 1))
        .unwrap();
    history
        .push(select(&circle, false), op("chamfer", false, 1))
        .unwrap();
    history
        .push(select(&square, true), op("fillet", true, 1))
        .unwrap();
    check(
        &history,
        circle_cut("fillet", 1.0) + circle_cut("chamfer", 1.0) + square_fillet(1.0),
        "three edits",
    );
    // The circle's edits never touch the square hole's parents.
    for edit in &history.edits()[..2] {
        assert!(!edit.changed.iter().any(|id| square_ring.contains(id)));
    }
    // Replace the first edit (fillet 1 -> 2): later edits replayed natively.
    let before = history.clone();
    history.replace(0, op("fillet", true, 2)).unwrap();
    check(
        &history,
        circle_cut("fillet", 2.0) + circle_cut("chamfer", 1.0) + square_fillet(1.0),
        "replaced",
    );
    let mut fresh = NativeHistory::new(base.clone()).unwrap();
    fresh
        .push(select(&circle, true), op("fillet", true, 2))
        .unwrap();
    fresh
        .push(select(&circle, false), op("chamfer", false, 1))
        .unwrap();
    fresh
        .push(select(&square, true), op("fillet", true, 1))
        .unwrap();
    assert_eq!(
        fresh.body(),
        history.body(),
        "replay equals a fresh history"
    );
    // The square hole's edit is replayed on a new operand but its parents
    // are the same as before the replacement (outside the circle's support).
    for (a, b) in history
        .body()
        .parents
        .iter()
        .zip(before.body().parents.iter())
    {
        if square_ring.contains(&a.id) && !history.edits()[0].changed.contains(&a.id) {
            assert_eq!(a, b);
        }
    }
    // Remove the middle edit.
    history.remove(1).unwrap();
    check(
        &history,
        circle_cut("fillet", 2.0) + square_fillet(1.0),
        "removed",
    );
    assert_eq!(history.edits().len(), 2);
    // An impossible replacement (beyond the height) is refused atomically.
    let kept = history.clone();
    assert!(history.replace(0, op("fillet", true, 100)).is_err());
    assert_eq!(history, kept);
    // Undo, then the base again.
    history.undo(None).unwrap().unwrap();
    history.undo(None).unwrap().unwrap();
    assert!(history.undo(None).unwrap().is_none());
    assert_eq!(history.body(), &base);
}

/// Two contours of one cap edited natively in sequence on parents that
/// touch both (a ring between the outline and a hole): the second edit
/// composes its localized profile on the first one's treated spans
/// (`X = q2 X1 + p2 Q W D2`, ...), in either order and with different
/// sizes; the removed volume is the sum of the independent oracles (outline:
/// `P d - 4 d^2` integrated, hole: Pappus), both orders give the same body,
/// and the history path (S2) removes the same volume.
#[test]
fn native_cap_edits_compose_on_one_cap() {
    use section_patches::{edit_cap, NativeCapSelection};
    use solidcraft_trivariate::nurbs_body::NurbsBody;
    use std::f64::consts::PI;
    let recipe = corpus::recipe(&corpus::Spec {
        id: "one-cap".into(),
        outline: corpus::Outline::Rectangle,
        unit: 1,
        height: 8,
        holes: vec![corpus::Hole::Circle],
        pocket: None,
    });
    let loaded =
        NurbsBody::from_json(&section_patches::native_body(&recipe).unwrap().to_json()).unwrap();
    let base = body_volume(&loaded);
    let (hole, ring) = wall_feature(&loaded, "hole0-op");
    let (outline, outer) = wall_feature(&loaded, "one-cap-op");
    assert!(
        ring.intersection(&outer).count() > 0,
        "parents touch both contours"
    );
    let outline_cut = |kind: &str, d: f64| {
        let (i1, i2) = if kind == "chamfer" {
            (d * d / 2.0, d.powi(3) / 3.0)
        } else {
            (d * d * (1.0 - PI / 4.0), d.powi(3) * (5.0 / 3.0 - PI / 2.0))
        };
        120.0 * i1 - 4.0 * i2
    };
    let hole_cut = |kind: &str, r: f64| {
        let (area, moment) = if kind == "chamfer" {
            (r * r / 2.0, r.powi(3) / 6.0)
        } else {
            (r * r * (1.0 - PI / 4.0), r.powi(3) * (5.0 / 6.0 - PI / 4.0))
        };
        2.0 * PI * (3.0 * area + moment)
    };
    for (outline_op, outline_n, hole_op, hole_n, d) in [
        ("chamfer", 1, "fillet", 2, 1),
        ("fillet", 1, "chamfer", 1, 2),
        ("fillet", 3, "fillet", 1, 2),
    ] {
        let mut bodies = Vec::new();
        for outline_first in [true, false] {
            let first = |b: &NurbsBody, feature: &String, kind: &str, n: i128| {
                edit_cap(
                    b,
                    &NativeCapSelection {
                        wall_feature: feature.clone(),
                        upper: true,
                    },
                    cap("x", true, kind, n, d).operation,
                )
            };
            let steps = if outline_first {
                [(&outline, outline_op, outline_n), (&hole, hole_op, hole_n)]
            } else {
                [(&hole, hole_op, hole_n), (&outline, outline_op, outline_n)]
            };
            let one = first(&loaded, steps[0].0, steps[0].1, steps[0].2)
                .unwrap_or_else(|e| panic!("{outline_op}/{hole_op} first: {e}"));
            let two = first(
                &NurbsBody::from_json(&one.body.to_json()).unwrap(),
                steps[1].0,
                steps[1].1,
                steps[1].2,
            )
            .unwrap_or_else(|e| {
                panic!("{outline_op}/{hole_op} outline first {outline_first}: {e}")
            });
            let expected = outline_cut(outline_op, outline_n as f64 / d as f64)
                + hole_cut(hole_op, hole_n as f64 / d as f64);
            let removed = base - body_volume(&two.body);
            assert!(
                (removed - expected).abs() < 1e-6 * expected,
                "{outline_op}/{hole_op} outline first {outline_first}: {removed} vs {expected}"
            );
            bodies.push(two.body);
        }
        assert_eq!(
            bodies[0].parents, bodies[1].parents,
            "{outline_op}/{hole_op}: both orders give the same parents"
        );
        let history = section_patches::native_body_capped(
            &recipe,
            &[
                cap("one-cap-outline", true, outline_op, outline_n, d),
                cap("hole0", true, hole_op, hole_n, d),
            ],
        );
        if let Ok(h) = history {
            let other = base - body_volume(&h);
            let removed = base - body_volume(&bodies[0]);
            assert!(
                (removed - other).abs() < 1e-6 * removed,
                "{removed} vs history {other}"
            );
        }
    }
}

/// Persistent native feature (LOT 1 of the S3 integration): two native
/// edits written to a sidecar revision and read back without the planner
/// (the reopened feature has no section body built), same body, a further
/// native edit and a replacement on the reopened feature, the older
/// revision still readable (undo), digest/UUID/context tampering refused or
/// recertified, controlled duplication.
#[test]
fn native_features_persist_and_resume_native_edits() {
    use section_patches::{
        reference_from_json, reference_json, revision_path, verified_revision, EditEngine,
        NativeFeature,
    };
    use std::f64::consts::PI;
    let recipe = corpus::recipe(&corpus::Spec {
        id: "persist".into(),
        outline: corpus::Outline::Rectangle,
        unit: 1,
        height: 8,
        holes: vec![corpus::Hole::Circle, corpus::Hole::Square],
        pocket: None,
    });
    let op = |kind: &str, upper: bool, n: i128, d: i128| cap("x", upper, kind, n, d).operation;
    let mut feature = NativeFeature::new("u-1".into(), recipe.clone()).unwrap();
    let base = body_volume(feature.body());
    let first = feature
        .cap_edit("hole0", true, op("fillet", true, 1, 1))
        .unwrap();
    let second = feature
        .cap_edit("persist-outline", true, op("chamfer", true, 1, 1))
        .unwrap();
    assert_eq!((first.treatment, second.treatment), ("added", "added"));
    for e in feature.edits() {
        assert_eq!(e.engine, EditEngine::NativeParentEdit);
    }
    let (text1, rev1) = feature.revision();
    let reference = reference_from_json(&reference_json("u-1", &rev1, Some(7))).unwrap();
    assert_eq!(
        revision_path("u-1", &rev1),
        format!("native-u-1-{}.json", &rev1[7..])
    );
    // Reopen: the stored state is reused (no planner, no replay).
    let reopened = verified_revision(&text1, &reference).unwrap();
    assert_eq!(reopened.body(), feature.body());
    assert_eq!(reopened.edits(), feature.edits());
    // A further native edit and a replacement on the reopened feature.
    let mut resumed = reopened.clone();
    let third = resumed
        .cap_edit("hole0", false, op("chamfer", false, 1, 2))
        .unwrap();
    assert_eq!(third.edit.engine, EditEngine::NativeParentEdit);
    let replaced = resumed
        .cap_edit("hole0", true, op("fillet", true, 3, 2))
        .unwrap();
    assert_eq!((replaced.treatment, replaced.index), ("replaced", 0));
    let r = 1.5f64;
    let fillet = 2.0 * PI * (3.0 * r * r * (1.0 - PI / 4.0) + r.powi(3) * (5.0 / 6.0 - PI / 4.0));
    let chamfer_hole = 2.0 * PI * (3.0 * 0.125 + 0.125 / 6.0);
    let outline = 120.0 * 0.5 - 4.0 / 3.0;
    let removed = base - body_volume(resumed.body());
    let expected = fillet + chamfer_hole + outline;
    assert!(
        (removed - expected).abs() < 1e-6 * expected,
        "{removed} vs {expected}"
    );
    // The same definition built from scratch gives the same body.
    let mut fresh = NativeFeature::new("u-1".into(), recipe.clone()).unwrap();
    fresh
        .cap_edit("hole0", true, op("fillet", true, 3, 2))
        .unwrap();
    fresh
        .cap_edit("persist-outline", true, op("chamfer", true, 1, 1))
        .unwrap();
    fresh
        .cap_edit("hole0", false, op("chamfer", false, 1, 2))
        .unwrap();
    assert_eq!(fresh.body(), resumed.body());
    // The older revision is still readable (undo after save).
    let (text2, rev2) = resumed.revision();
    assert_ne!(rev1, rev2);
    assert_eq!(
        verified_revision(&text1, &reference).unwrap().body(),
        feature.body()
    );
    // Tampering: wrong digest, wrong UUID, stale context.
    let mut wrong = reference.clone();
    wrong.revision = rev2.clone();
    assert!(verified_revision(&text1, &wrong).is_err());
    let mut other = reference.clone();
    other.uuid = "u-2".into();
    other.revision = rev1.clone();
    assert!(verified_revision(&text1, &other).is_err());
    let digest = |t: &str| solidcraft_trivariate::digest::sha256_hex(t.as_bytes());
    let corrupt = text2.replacen("\"chamfer\"", "\"fillet\"", 1);
    let mut corrupted = reference.clone();
    corrupted.uuid = "u-1".into();
    corrupted.revision = digest(&corrupt);
    assert!(
        verified_revision(&corrupt, &corrupted).is_err(),
        "edited definition"
    );
    let context = solidcraft_trivariate::json::parse(&text2)
        .unwrap()
        .field("context")
        .unwrap()
        .text()
        .unwrap()
        .to_owned();
    let stale = text2.replace(&context, "an older kernel");
    let mut stale_ref = reference.clone();
    stale_ref.revision = digest(&stale);
    let rebuilt = verified_revision(&stale, &stale_ref).unwrap();
    assert_eq!(
        rebuilt.body(),
        resumed.body(),
        "recertified from the definition"
    );
    // Controlled duplication: a new identity, same state, own revisions.
    let copy = resumed.duplicate("u-3".into());
    assert_eq!(copy.body(), resumed.body());
    assert_ne!(copy.revision().1, rev2);
    // Atomic refusal: an impossible edit leaves the feature unchanged.
    let kept = resumed.revision();
    assert!(resumed
        .cap_edit("persist-outline", false, op("fillet", false, 100, 1))
        .is_err());
    assert_eq!(resumed.revision(), kept);
}

/// D-S3.2: a native edit that folds on the existing partition (generated
/// spline holes where the base plan cannot carry the treatment) is rebuilt
/// by the section path on another plan variant, reported with its reason,
/// and keeps every earlier edit (the outline chamfer done natively before
/// it); the next edit is native again on the rebuilt state; the revision
/// round trip keeps the engines.
#[test]
fn native_features_report_section_rebuilds_after_folds() {
    use section_patches::{
        reference_from_json, reference_json, verified_revision, EditEngine, NativeFeature,
    };
    use std::f64::consts::PI;
    let mut checked = 0;
    for (case, n, sketch, perimeter, _) in generated_spline_holes() {
        if ![5, 17, 23].contains(&case) {
            continue;
        }
        let op = |kind: &str, upper: bool, n: i128, d: i128| cap("x", upper, kind, n, d).operation;
        let mut feature = NativeFeature::new(format!("case-{case}"), sketch.clone()).unwrap();
        let base = body_volume(feature.body());
        feature
            .cap_edit("sk-outline", true, op("chamfer", true, 1, 2))
            .unwrap();
        let Ok(_) = feature.cap_edit("sk-hole1", true, op("fillet", true, 1, 1)) else {
            // Neither path admits it: refused atomically.
            assert_eq!(feature.edits().len(), 1);
            continue;
        };
        let rebuilt = feature
            .edits()
            .iter()
            .filter(|e| matches!(&e.engine, EditEngine::SectionRebuild { .. }))
            .count();
        for e in feature.edits() {
            if let EditEngine::SectionRebuild { reason, .. } = &e.engine {
                assert!(
                    reason.starts_with("native_cap_cell_"),
                    "case {case}: {reason}"
                );
            }
        }
        if rebuilt == 0 {
            continue;
        }
        let a: f64 = 0.5;
        let expected = 100.0 * a * a / 2.0 - 4.0 * a.powi(3) / 3.0
            + perimeter * (1.0 - PI / 4.0)
            + PI * (5.0 / 3.0 - PI / 2.0);
        let removed = base - body_volume(feature.body());
        assert!(
            (removed - expected).abs() < perimeter * 1e-3 + 1e-6,
            "case {case} n{n}: earlier edit kept: {removed} vs {expected}"
        );
        let next = feature
            .cap_edit("sk-outline", false, op("chamfer", false, 1, 2))
            .unwrap();
        assert_eq!(
            next.edit.engine,
            EditEngine::NativeParentEdit,
            "case {case}"
        );
        let (text, rev) = feature.revision();
        let reference = reference_from_json(&reference_json(feature.uuid(), &rev, None)).unwrap();
        let reopened = verified_revision(&text, &reference).unwrap();
        assert_eq!(reopened.edits(), feature.edits());
        assert_eq!(reopened.body(), feature.body());
        checked += 1;
    }
    assert!(checked > 0, "no fold was exercised");
}

#[test]
#[ignore = "diagnostic"]
fn print_native_cap_edit() {
    use section_patches::{edit_cap, NativeCapSelection};
    use solidcraft_trivariate::nurbs_body::NurbsBody;
    let recipe = two_square_holes(0, 1, [0, 0]);
    let loaded =
        NurbsBody::from_json(&section_patches::native_body(&recipe).unwrap().to_json()).unwrap();
    let stats = |b: &NurbsBody| {
        (
            b.parents.len(),
            b.parents
                .iter()
                .map(|p| p.extract_bezier().unwrap().len())
                .sum::<usize>(),
            b.parents.iter().map(|p| p.controls.len()).sum::<usize>(),
        )
    };
    let (feature, ring) = wall_feature(&loaded, "hole0-op");
    let (_, other) = wall_feature(&loaded, "hole1-op");
    println!(
        "input: parents/spans/controls {:?}, interfaces {}",
        stats(&loaded),
        loaded.interfaces.len()
    );
    println!("hole0 wall parents {ring:?}; hole1 wall parents {other:?}");
    let op = cap("x", true, "fillet", 1, 1).operation;
    let edit = edit_cap(
        &loaded,
        &NativeCapSelection {
            wall_feature: feature,
            upper: true,
        },
        op,
    )
    .unwrap();
    let unchanged: Vec<&String> = edit
        .body
        .parents
        .iter()
        .map(|p| &p.id)
        .filter(|id| !edit.changed.contains(id))
        .collect();
    println!(
        "fillet r1 top: parents/spans/controls {:?}; changed {:?}; unchanged {:?}; protected interfaces {}; certified cells {}",
        stats(&edit.body), edit.changed, unchanged, edit.protected_interfaces, edit.certified_cells
    );
}

/// Composition on native results: a top fillet, then a bottom chamfer of the
/// same hole applied to the native result of the first edit (no planner).
/// The first treatment is kept exactly, parents outside the support stay
/// byte-identical, the removed volume is the sum of both oracles.
#[test]
fn native_cap_edits_compose_on_native_results() {
    use section_patches::{edit_cap, NativeCapSelection};
    use solidcraft_trivariate::nurbs_body::NurbsBody;
    use std::f64::consts::PI;
    for (quarter, k, t) in [(0u8, 1i64, [0i64, 0i64]), (3, 2, [5, -2])] {
        let recipe = two_square_holes(quarter, k, t);
        let loaded =
            NurbsBody::from_json(&section_patches::native_body(&recipe).unwrap().to_json())
                .unwrap();
        let (feature, _) = wall_feature(&loaded, "hole0-op");
        let (_, other_ring) = wall_feature(&loaded, "hole1-op");
        let base = body_volume(&loaded);
        let hole = recipe.field("operations").unwrap().items().unwrap()[0].clone();
        let v = hole.field("vertices").unwrap().items().unwrap();
        let p = |i: usize| -> [f64; 2] {
            let c = v[i].items().unwrap();
            [c[0].number::<f64>().unwrap(), c[1].number::<f64>().unwrap()]
        };
        let perimeter = 4.0 * ((p(1)[0] - p(0)[0]).powi(2) + (p(1)[1] - p(0)[1]).powi(2)).sqrt();
        let r = k as f64;
        let fillet =
            perimeter * r * r * (1.0 - PI / 4.0) + 4.0 * r.powi(3) * (5.0 / 3.0 - PI / 2.0);
        let chamfer = perimeter * r * r / 2.0 + 4.0 * r.powi(3) / 3.0;
        let first = edit_cap(
            &loaded,
            &NativeCapSelection {
                wall_feature: feature.clone(),
                upper: true,
            },
            cap("x", true, "fillet", k as i128, 1).operation,
        )
        .unwrap();
        // Through the codec again: the second edit receives a loaded body.
        let stored = NurbsBody::from_json(&first.body.to_json()).unwrap();
        let second = edit_cap(
            &stored,
            &NativeCapSelection {
                wall_feature: feature.clone(),
                upper: false,
            },
            cap("x", false, "chamfer", k as i128, 1).operation,
        )
        .unwrap_or_else(|e| panic!("q{quarter}: {e}"));
        for (a, b) in second.body.parents.iter().zip(&loaded.parents) {
            if other_ring.contains(&a.id) || !first.changed.contains(&a.id) {
                assert_eq!(a, b, "{} untouched", a.id);
            }
        }
        let removed = base - body_volume(&second.body);
        assert!(
            (removed - fillet - chamfer).abs() < 1e-5 * k.pow(3) as f64,
            "q{quarter}: {removed} vs {}",
            fillet + chamfer
        );
        let roles: Vec<String> = second
            .body
            .boundary_regions
            .iter()
            .filter_map(|r| r.lineage.field("role").ok()?.text().ok().map(str::to_owned))
            .collect();
        assert!(
            roles.iter().any(|r| r == "cap_fillet") && roles.iter().any(|r| r == "cap_chamfer")
        );
        // The same cap again is refused (its span is no longer free).
        assert!(edit_cap(
            &second.body,
            &NativeCapSelection {
                wall_feature: feature,
                upper: true
            },
            cap("x", true, "fillet", 1, 2).operation,
        )
        .is_err());
    }
}

#[test]
#[ignore = "diagnostic"]
fn print_history_two_caps() {
    let path = std::env::var("PATCH_HISTORY").unwrap();
    let json = solidcraft_trivariate::json::parse(&std::fs::read_to_string(path).unwrap()).unwrap();
    for order in [
        [("sketch3-hole1", "fillet"), ("sketch3-outline", "chamfer")],
        [("sketch3-outline", "chamfer"), ("sketch3-hole1", "fillet")],
    ] {
        let mut history = section_patches::SectionHistory::from_json(&json).unwrap();
        for (contour, op) in order {
            println!(
                "{contour} {op}: {:?}",
                history.treat_cap(cap(contour, true, op, 1, 1)).map(|_| ())
            );
        }
        let alone = |contour: &str, op: &str| {
            let mut h = section_patches::SectionHistory::from_json(&json).unwrap();
            h.treat_cap(cap(contour, true, op, 1, 1)).unwrap();
            body_volume(&h.body().unwrap())
        };
        let base = body_volume(
            &section_patches::SectionHistory::from_json(&json)
                .unwrap()
                .body()
                .unwrap(),
        );
        let both = body_volume(&history.body().unwrap());
        let sum = (base - alone(order[0].0, order[0].1)) + (base - alone(order[1].0, order[1].1));
        println!(
            "removed together {:.6} mm3, sum alone {sum:.6} mm3",
            base - both
        );
    }
}

/// Treatments of different contours of one cap face are independent
/// (localized height per contour): every pair of operations and sizes on
/// two holes of the same cap, both orders, removes the sum of the mitered
/// oracles of each contour; the body does not depend on the order.
#[test]
fn mixed_cap_operations_share_one_cap_face() {
    use std::f64::consts::PI;
    for (quarter, k, t) in [(0u8, 1i64, [0i64, 0i64]), (1, 2, [3, -5])] {
        let recipe = two_square_holes(quarter, k, t);
        let ops = recipe.field("operations").unwrap().items().unwrap();
        let id = |i: usize| ops[i].field("id").unwrap().text().unwrap().to_owned();
        let side = |i: usize| {
            let v = ops[i].field("vertices").unwrap().items().unwrap();
            let p = |j: usize| -> [f64; 2] {
                let c = v[j].items().unwrap();
                [c[0].number::<f64>().unwrap(), c[1].number::<f64>().unwrap()]
            };
            ((p(1)[0] - p(0)[0]).powi(2) + (p(1)[1] - p(0)[1]).powi(2)).sqrt()
        };
        let base = body_volume(&section_patches::native_body(&recipe).unwrap());
        let oracle = |op: &str, s: f64, r: f64| {
            if op == "fillet" {
                4.0 * s * r * r * (1.0 - PI / 4.0) + 4.0 * r.powi(3) * (5.0 / 3.0 - PI / 2.0)
            } else {
                4.0 * s * r * r / 2.0 + 4.0 * r.powi(3) / 3.0
            }
        };
        for (first, second) in [
            (("fillet", 1i128), ("chamfer", 1i128)),
            (("fillet", 2), ("chamfer", 1)),
            (("fillet", 1), ("chamfer", 2)),
            (("fillet", 2), ("fillet", 1)),
            (("chamfer", 1), ("chamfer", 2)),
        ] {
            let caps = [
                cap(&id(0), true, first.0, first.1 * k as i128, 1),
                cap(&id(1), true, second.0, second.1 * k as i128, 1),
            ];
            let forward = section_patches::native_body_capped(&recipe, &caps)
                .unwrap_or_else(|e| panic!("q{quarter} {first:?} {second:?}: {e}"));
            let backward =
                section_patches::native_body_capped(&recipe, &[caps[1].clone(), caps[0].clone()])
                    .unwrap();
            forward.validate_structure().unwrap();
            let removed = base - body_volume(&forward);
            let expected = oracle(first.0, side(0), (first.1 * k as i128) as f64)
                + oracle(second.0, side(1), (second.1 * k as i128) as f64);
            assert!(
                (removed - expected).abs() < 1e-5 * k.pow(3) as f64,
                "q{quarter} {first:?} {second:?}: {removed} vs {expected}"
            );
            assert!((body_volume(&backward) - body_volume(&forward)).abs() < 1e-9);
        }
    }
}

#[test]
#[ignore = "diagnostic"]
fn time_history_caps() {
    let path = std::env::var("PATCH_HISTORY").unwrap();
    let json = solidcraft_trivariate::json::parse(&std::fs::read_to_string(path).unwrap()).unwrap();
    let t = std::time::Instant::now();
    section_patches::SectionHistory::from_json(&json)
        .unwrap()
        .body()
        .unwrap();
    println!("plain {:?}", t.elapsed());
    for steps in [
        vec![("sketch3-hole1", "fillet")],
        vec![("sketch3-outline", "chamfer")],
        vec![("sketch3-hole1", "fillet"), ("sketch3-outline", "chamfer")],
    ] {
        let mut h = section_patches::SectionHistory::from_json(&json).unwrap();
        for (c, op) in &steps {
            h.treat_cap(cap(c, true, op, 1, 1)).unwrap();
        }
        let t = std::time::Instant::now();
        h.body().unwrap();
        println!("{steps:?} {:?}", t.elapsed());
    }
}

#[test]
#[ignore = "diagnostic"]
fn print_spline_wall_regions_after_outline_chamfer() {
    let path = std::env::var("PATCH_HISTORY").unwrap();
    let json = solidcraft_trivariate::json::parse(&std::fs::read_to_string(path).unwrap()).unwrap();
    let mut h = section_patches::SectionHistory::from_json(&json).unwrap();
    h.treat_cap(cap("sketch3-outline", true, "chamfer", 1, 1))
        .unwrap();
    let body = h.body().unwrap();
    for r in &body.boundary_regions {
        let role = r
            .lineage
            .field("role")
            .ok()
            .and_then(|v| v.text().ok())
            .unwrap_or("?");
        let p = body
            .parents
            .iter()
            .find(|p| p.id == r.region.parent_id)
            .unwrap();
        println!(
            "{} {} {} axis{} w{:?} wknots {:?}",
            r.feature, role, r.region.parent_id, r.region.axis, r.region.domain[1], p.knots[2]
        );
    }
}

/// Host faces are design regions: the split-edge export writes one face per
/// wall region and one per planar cap feature (interior knots and parent
/// interfaces are not host edges), so exact knot
/// refinements of the parents (here in height, the direction of the cap
/// treatment knots) change neither the face count nor the face order nor
/// the face-to-region map; the export still sews into a closed shell.
#[test]
fn host_faces_are_design_regions_under_knot_refinement() {
    use solidcraft_trivariate::constraint_system::Ratio;
    let mut state = 0x2026_1206u64;
    let mut next = |n: u64| {
        state = state
            .wrapping_mul(6364136223846793005)
            .wrapping_add(1442695040888963407);
        (state >> 33) % n
    };
    let mut bodies = Vec::new();
    for case in [3, 7, 12, 17, 21] {
        let recipe = corpus::recipe(&corpus::spec(case, SEED));
        bodies.push(section_patches::native_body(&recipe).unwrap());
    }
    let holes = two_square_holes(0, 1, [0, 0]);
    let ops = holes.field("operations").unwrap().items().unwrap();
    let id = |i: usize| ops[i].field("id").unwrap().text().unwrap().to_owned();
    bodies.push(
        section_patches::native_body_capped(
            &holes,
            &[
                cap(&id(0), true, "fillet", 1, 1),
                cap(&id(1), true, "chamfer", 2, 1),
            ],
        )
        .unwrap(),
    );
    for body in bodies {
        let regions = body.split_edge_face_regions().unwrap();
        // One host face per wall region, in region order; the planar cap
        // regions of one feature are merged into one host face each.
        let walls: Vec<usize> = (0..body.boundary_regions.len())
            .filter(|&r| body.boundary_regions[r].region.axis != 2)
            .collect();
        assert_eq!(
            regions
                .iter()
                .copied()
                .filter(|&r| body.boundary_regions[r].region.axis != 2)
                .collect::<Vec<_>>(),
            walls,
            "one host face per wall region, in region order"
        );
        let mut caps: Vec<&str> = regions
            .iter()
            .filter(|&&r| body.boundary_regions[r].region.axis == 2)
            .map(|&r| body.boundary_regions[r].feature.as_str())
            .collect();
        let count = caps.len();
        caps.sort();
        caps.dedup();
        assert_eq!(caps.len(), count, "one host face per cap feature");
        let faces = |b: &solidcraft_trivariate::nurbs_body::NurbsBody| {
            b.export_step_split_edges()
                .unwrap()
                .matches("ADVANCED_FACE")
                .count()
        };
        let before = faces(&body);
        let mut refined = body.clone();
        for _ in 0..3 {
            let k = next(refined.parents.len() as u64) as usize;
            let value = Ratio::new(1 + next(30) as i128, 31).unwrap();
            refined.parents[k] = refined.parents[k].insert_knot(2, value, 1).unwrap();
        }
        refined.validate_structure().unwrap();
        assert_eq!(refined.split_edge_face_regions().unwrap(), regions);
        assert_eq!(faces(&refined), before);
    }
}

#[test]
#[ignore = "diagnostic"]
fn write_region_face_steps() {
    let out = std::env::var("STEP_OUT").unwrap();
    let holes = two_square_holes(0, 1, [0, 0]);
    let ops = holes.field("operations").unwrap().items().unwrap();
    let id = |i: usize| ops[i].field("id").unwrap().text().unwrap().to_owned();
    let body = section_patches::native_body_capped(
        &holes,
        &[
            cap(&id(0), true, "fillet", 1, 1),
            cap(&id(1), true, "chamfer", 2, 1),
        ],
    )
    .unwrap();
    std::fs::write(
        format!("{out}/holes.step"),
        body.export_step_split_edges().unwrap(),
    )
    .unwrap();
    println!("holes volume {:.6}", body_volume(&body));
    if let Ok(path) = std::env::var("PATCH_HISTORY") {
        let json =
            solidcraft_trivariate::json::parse(&std::fs::read_to_string(path).unwrap()).unwrap();
        let mut h = section_patches::SectionHistory::from_json(&json).unwrap();
        h.treat_cap(cap("sketch3-outline", true, "chamfer", 1, 1))
            .unwrap();
        h.treat_cap(cap("sketch3-hole1", true, "fillet", 1, 1))
            .unwrap();
        let b = h.body().unwrap();
        std::fs::write(
            format!("{out}/owner.step"),
            b.export_step_split_edges().unwrap(),
        )
        .unwrap();
        println!("owner volume {:.6}", body_volume(&b));
    }
}

#[test]
#[ignore = "diagnostic"]
fn print_owner_chamfer_then_larger_fillet() {
    let path = std::env::var("PATCH_HISTORY").unwrap();
    let json = solidcraft_trivariate::json::parse(&std::fs::read_to_string(path).unwrap()).unwrap();
    let base = body_volume(
        &section_patches::SectionHistory::from_json(&json)
            .unwrap()
            .body()
            .unwrap(),
    );
    let alone = |c: &str, op: &str, n: i128| {
        let mut h = section_patches::SectionHistory::from_json(&json).unwrap();
        h.treat_cap(cap(c, true, op, n, 1)).unwrap();
        base - body_volume(&h.body().unwrap())
    };
    let sum = alone("sketch3-outline", "chamfer", 1) + alone("sketch3-hole1", "fillet", 2);
    for order in [
        [
            ("sketch3-outline", "chamfer", 1i128),
            ("sketch3-hole1", "fillet", 2i128),
        ],
        [
            ("sketch3-hole1", "fillet", 2),
            ("sketch3-outline", "chamfer", 1),
        ],
    ] {
        let mut h = section_patches::SectionHistory::from_json(&json).unwrap();
        let t = std::time::Instant::now();
        for (c, op, n) in order {
            println!(
                "{c} {op} {n}: {:?}",
                h.treat_cap(cap(c, true, op, n, 1)).map(|_| ())
            );
        }
        let removed = base - body_volume(&h.body().unwrap());
        println!(
            "removed {removed:.6} vs sum alone {sum:.6}; two builds {:?}",
            t.elapsed()
        );
    }
}

#[test]
#[ignore = "diagnostic"]
fn print_owner_locality() {
    let path = std::env::var("PATCH_HISTORY").unwrap();
    let json = solidcraft_trivariate::json::parse(&std::fs::read_to_string(path).unwrap()).unwrap();
    let base = section_patches::SectionHistory::from_json(&json)
        .unwrap()
        .body()
        .unwrap();
    for steps in [
        vec![("sketch3-outline", "chamfer", 1i128)],
        vec![("sketch3-hole1", "fillet", 1)],
        vec![("sketch3-hole1", "fillet", 2)],
        vec![
            ("sketch3-outline", "chamfer", 1),
            ("sketch3-hole1", "fillet", 2),
        ],
    ] {
        let mut h = section_patches::SectionHistory::from_json(&json).unwrap();
        for (c, op, n) in &steps {
            h.treat_cap(cap(c, true, op, *n, 1)).unwrap();
        }
        let b = h.body().unwrap();
        let same_ids = b
            .parents
            .iter()
            .map(|p| &p.id)
            .eq(base.parents.iter().map(|p| &p.id));
        let unchanged: Vec<&String> = b
            .parents
            .iter()
            .zip(&base.parents)
            .filter(|(x, y)| x == y)
            .map(|(x, _)| &x.id)
            .collect();
        println!(
            "{steps:?}: same plan ids {same_ids}, parents {} unchanged {:?}",
            b.parents.len(),
            unchanged
        );
    }
}

/// Locality of history edits (decision A): a cap treatment of one hole
/// leaves every parent that does not touch that hole byte-identical to the
/// base body, on the same plan.
#[test]
fn history_cap_edits_keep_parents_outside_their_support() {
    for (quarter, k, t) in [(0u8, 1i64, [0i64, 0i64]), (3, 2, [5, -2])] {
        let recipe = two_square_holes(quarter, k, t);
        let base = section_patches::native_body(&recipe).unwrap();
        let ops = recipe.field("operations").unwrap().items().unwrap();
        let id = |i: usize| ops[i].field("id").unwrap().text().unwrap().to_owned();
        let (_, other) = wall_feature(&base, "hole1-op");
        for op in ["fillet", "chamfer"] {
            let treated = section_patches::native_body_capped(
                &recipe,
                &[cap(&id(0), true, op, k as i128, 1)],
            )
            .unwrap();
            assert!(treated
                .parents
                .iter()
                .map(|p| &p.id)
                .eq(base.parents.iter().map(|p| &p.id)));
            let unchanged: Vec<&String> = treated
                .parents
                .iter()
                .zip(&base.parents)
                .filter(|(a, b)| a == b)
                .map(|(a, _)| &a.id)
                .collect();
            for p in &other {
                assert!(unchanged.contains(&p), "q{quarter} {op}: {p} changed");
            }
        }
    }
}

#[test]
#[ignore = "diagnostic"]
fn print_cube_three_edge_vertex() {
    use section_patches::{SectionHistory, TreatmentStep};
    use solidcraft_trivariate::edge_ops::EdgeOperation;
    let recipe = solidcraft_trivariate::json::parse(r#"{"base_operation_id":"cube-op","family":"sketch_layers_v2","height_mm":20,"operations":[],"outer":{"entity_ids":["a","b","c","d"],"id":"o","vertices":[[0,0],[20,0],[20,20],[0,20]]}}"#).unwrap();
    let out = std::env::var("STEP_OUT").ok();
    for (vop, vn, cop, cn) in [
        ("fillet", 2i128, "fillet", 2i128),
        ("fillet", 2, "fillet", 1),
        ("fillet", 1, "fillet", 2),
        ("fillet", 3, "chamfer", 1),
        ("chamfer", 2, "chamfer", 2),
        ("chamfer", 2, "fillet", 1),
    ] {
        let operation = if vop == "fillet" {
            EdgeOperation::Fillet {
                radius_mm: measure(vn, 1),
            }
        } else {
            EdgeOperation::Chamfer {
                setback_first_mm: measure(vn, 1),
                setback_second_mm: measure(vn, 1),
            }
        };
        let mut h = SectionHistory::new(recipe.clone()).unwrap();
        let base = body_volume(&h.body().unwrap());
        let vertical = h.push(TreatmentStep {
            contour: "o".into(),
            first: "a".into(),
            second: "b".into(),
            operation,
        });
        let top = h.treat_cap(cap("o", true, cop, cn, 1));
        let removed = h.body().map(|b| base - body_volume(&b)).unwrap_or(f64::NAN);
        println!(
            "vertical {vop} {vn} -> {:?}; top {cop} {cn} -> {:?}; removed {removed:.6}",
            vertical.map(|_| ()),
            top.map(|_| ())
        );
        if let (Some(dir), Ok(()), Ok(b)) = (&out, &top, h.body()) {
            std::fs::write(
                format!("{dir}/cube-{vop}{vn}-{cop}{cn}.step"),
                b.export_step_split_edges().unwrap(),
            )
            .unwrap();
        }
    }
}

/// Vertex where three treated edges meet (cube corner): a vertical edge
/// treatment then the whole top contour, against the independent analytic
/// oracle of `docs/reviews/2026-12-06-three-fillet-vertex` (SMLib agrees on
/// the unequal cases). Equal radii: the cap offset collapses the vertical
/// fillet's arc to its centre on the cap (sphere corner), certified with
/// the collapse on a single side of the corner cell; a cap radius beyond
/// the vertical radius is refused before construction.
#[test]
fn cube_vertex_with_three_treated_edges() {
    use section_patches::{SectionHistory, TreatmentStep};
    use solidcraft_trivariate::edge_ops::EdgeOperation;
    use std::f64::consts::PI;
    let cube = solidcraft_trivariate::json::parse(r#"{"base_operation_id":"cube-op","family":"sketch_layers_v2","height_mm":20,"operations":[],"outer":{"entity_ids":["a","b","c","d"],"id":"o","vertices":[[0,0],[20,0],[20,20],[0,20]]}}"#).unwrap();
    let h = 20.0f64;
    let fillet = |n| EdgeOperation::Fillet {
        radius_mm: measure(n, 1),
    };
    // Removed volume: vertical fillet R on one vertex, then the whole top
    // contour (side L) with a cap fillet or chamfer a <= R.
    let oracle = |l: f64, r: f64, a: f64, cap_fillet: bool| {
        let p = 4.0 * l - (2.0 - PI / 2.0) * r;
        let k = 3.0 + PI / 4.0;
        let cap = if cap_fillet {
            p * a * a * (1.0 - PI / 4.0) - k * a.powi(3) * (5.0 / 3.0 - PI / 2.0)
        } else {
            p * a * a / 2.0 - k * a.powi(3) / 3.0
        };
        h * r * r * (1.0 - PI / 4.0) + cap
    };
    let run = |recipe: &Json, r: i128, op: &str, a: i128| {
        let mut history = SectionHistory::new(recipe.clone()).unwrap();
        let base = body_volume(&history.body().unwrap());
        history
            .push(TreatmentStep {
                contour: "o".into(),
                first: "a".into(),
                second: "b".into(),
                operation: fillet(r),
            })
            .unwrap();
        let before = history.clone();
        let result = history.treat_cap(cap("o", true, op, a, 1));
        if result.is_err() {
            assert_eq!(history, before, "a refusal leaves the history unchanged");
        }
        result.map(|_| base - body_volume(&history.body().unwrap()))
    };
    for (quarter, k, t) in [
        (0u8, 1i64, [0i64, 0i64]),
        (1, 1, [7, -3]),
        (2, 2, [0, 5]),
        (3, 1, [-4, -4]),
    ] {
        let recipe = moved(&cube, quarter, k, t);
        let l = 20.0 * k as f64;
        let kk = k as i128;
        // Unequal sizes (torus at the vertex) and equal radii (the cap
        // offset collapses the vertical fillet's arc: sphere corner).
        for (r, op, a) in [
            (2i128, "fillet", 1i128),
            (3, "chamfer", 1),
            (2, "fillet", 2),
            (1, "fillet", 1),
        ] {
            let removed = run(&recipe, r * kk, op, a * kk)
                .unwrap_or_else(|e| panic!("q{quarter} k{k} {r} {op} {a}: {e}"));
            let expected = oracle(l, (r * kk) as f64, (a * kk) as f64, op == "fillet");
            assert!(
                (removed - expected).abs() < 1e-5 * (k * k * k) as f64,
                "q{quarter} k{k} {r} {op} {a}: {removed} vs {expected}"
            );
        }
        assert_eq!(
            run(&recipe, kk, "fillet", 2 * kk),
            Err("cap_treatment_offset_reaches_arc_centre")
        );
    }
    // A true 3D homothety (plane and height scaled by 2, sizes by 2): every
    // removed volume is multiplied by 8.
    let scaled = solidcraft_trivariate::json::parse(r#"{"base_operation_id":"cube-op","family":"sketch_layers_v2","height_mm":40,"operations":[],"outer":{"entity_ids":["a","b","c","d"],"id":"o","vertices":[[0,0],[40,0],[40,40],[0,40]]}}"#).unwrap();
    for (r, op, a) in [
        (2i128, "fillet", 2i128),
        (2, "fillet", 1),
        (3, "chamfer", 1),
    ] {
        let small = run(&cube, r, op, a).unwrap();
        let large = run(&scaled, 2 * r, op, 2 * a).unwrap();
        assert!(
            (large - 8.0 * small).abs() < 1e-4,
            "{r} {op} {a}: {large} vs 8 x {small}"
        );
    }
}

/// Edits report whether they stayed on the base body's plan (embedded edit
/// of the base parents) or needed another partition (decision A asks for
/// the base plan; a re-partition is reported, never silent).
#[test]
fn cap_edits_report_whether_they_stay_on_the_base_plan() {
    let recipe = two_square_holes(0, 1, [0, 0]);
    let ops = recipe.field("operations").unwrap().items().unwrap();
    let id = ops[0].field("id").unwrap().text().unwrap().to_owned();
    let mut history = section_patches::SectionHistory::new(recipe).unwrap();
    assert!(history.on_base_plan().unwrap());
    history.treat_cap(cap(&id, true, "fillet", 1, 1)).unwrap();
    assert!(
        history.on_base_plan().unwrap(),
        "a small fillet on one hole is an embedded edit"
    );
}

#[test]
#[ignore = "diagnostic"]
fn print_owner_edit_kind() {
    let path = std::env::var("PATCH_HISTORY").unwrap();
    let json = solidcraft_trivariate::json::parse(&std::fs::read_to_string(path).unwrap()).unwrap();
    for steps in [
        vec![("sketch3-hole1", "fillet", 2i128)],
        vec![
            ("sketch3-outline", "chamfer", 1),
            ("sketch3-hole1", "fillet", 2),
        ],
    ] {
        let mut h = section_patches::SectionHistory::from_json(&json).unwrap();
        for (c, op, n) in &steps {
            h.treat_cap(cap(c, true, op, *n, 1)).unwrap();
        }
        println!("{steps:?}: on base plan {:?}", h.on_base_plan());
    }
}

/// A saved history records its plan variant, the digest of its certified
/// body and the validation context; reading it back replays that variant
/// without certifying the cap cells again only when the rebuilt body has
/// exactly that digest in the same context. A tampered variant, digest or
/// context is never trusted: the body is certified again and equals the
/// certified one.
#[test]
fn reopened_histories_replay_the_certified_body_exactly() {
    let recipe = two_square_holes(0, 1, [0, 0]);
    let ops = recipe.field("operations").unwrap().items().unwrap();
    let id = |i: usize| ops[i].field("id").unwrap().text().unwrap().to_owned();
    let mut history = section_patches::SectionHistory::new(recipe.clone()).unwrap();
    history
        .treat_cap(cap(&id(0), true, "fillet", 1, 1))
        .unwrap();
    history
        .treat_cap(cap(&id(1), true, "chamfer", 2, 1))
        .unwrap();
    let saved = history.to_json();
    assert!(saved.field("replay").unwrap().field("plan_variant").is_ok());
    let reopened = section_patches::SectionHistory::from_json(&saved).unwrap();
    assert_eq!(reopened, history);
    assert_eq!(reopened.body().unwrap(), history.body().unwrap());
    assert_eq!(
        reopened.on_base_plan().unwrap(),
        history.on_base_plan().unwrap()
    );
    let replay = saved.field("replay").unwrap();
    assert_eq!(
        reopened.to_json().field("replay").unwrap(),
        replay,
        "the certificate record is stable"
    );
    let digest = replay
        .field("body_digest")
        .unwrap()
        .text()
        .unwrap()
        .to_owned();
    let context = replay.field("context").unwrap().text().unwrap().to_owned();
    let variant: usize = replay.field("plan_variant").unwrap().number().unwrap();
    let text = saved.to_string();
    let other_variant = usize::from(variant == 0);
    for tampered in [
        text.replace(&digest, "sha256:00"),
        text.replace(&context, "another kernel"),
        text.replace(
            &format!("\"plan_variant\":{variant}"),
            &format!("\"plan_variant\":{other_variant}"),
        ),
    ] {
        assert_ne!(tampered, text);
        let json = solidcraft_trivariate::json::parse(&tampered).unwrap();
        let reopened = section_patches::SectionHistory::from_json(&json).unwrap();
        assert_eq!(reopened.body().unwrap(), history.body().unwrap());
    }
}

#[test]
#[ignore = "diagnostic"]
fn print_owner_plan_variant() {
    let path = std::env::var("PATCH_HISTORY").unwrap();
    let json = solidcraft_trivariate::json::parse(&std::fs::read_to_string(path).unwrap()).unwrap();
    let mut h = section_patches::SectionHistory::from_json(&json).unwrap();
    h.treat_cap(cap("sketch3-outline", true, "chamfer", 1, 1))
        .unwrap();
    h.treat_cap(cap("sketch3-hole1", true, "fillet", 2, 1))
        .unwrap();
    println!("replay {}", h.to_json().field("replay").unwrap());
}

#[test]
#[ignore = "diagnostic"]
fn print_native_cap_circle() {
    use section_patches::{edit_cap, NativeCapSelection};
    use solidcraft_trivariate::nurbs_body::NurbsBody;
    let recipe = corpus::recipe(&corpus::Spec {
        id: "native-circle".into(),
        outline: corpus::Outline::Rectangle,
        unit: 1,
        height: 8,
        holes: vec![corpus::Hole::Circle, corpus::Hole::Square],
        pocket: None,
    });
    let loaded =
        NurbsBody::from_json(&section_patches::native_body(&recipe).unwrap().to_json()).unwrap();
    let (feature, ring) = wall_feature(&loaded, "hole0-op");
    for p in loaded.parents.iter().filter(|p| ring.contains(&p.id)) {
        println!(
            "{} deg {:?} shape {:?} knots {:?}",
            p.id, p.degrees, p.shape, p.knots
        );
        for (n, c) in p
            .controls
            .iter()
            .enumerate()
            .filter(|(n, _)| n % p.shape[2] == 0)
        {
            println!("  {n}: {c:?}");
        }
    }
    for (operation, upper) in [("chamfer", true), ("fillet", true), ("fillet", false)] {
        for size in [1, 2] {
            let op = cap("x", upper, operation, size, 2).operation;
            let r = edit_cap(
                &loaded,
                &NativeCapSelection {
                    wall_feature: feature.clone(),
                    upper,
                },
                op,
            );
            println!(
                "{operation} {upper} {size}/2: {:?}",
                r.map(|e| (e.changed, e.certified_cells))
            );
        }
    }
}

#[test]
#[ignore = "diagnostic"]
fn print_native_cap_spline() {
    use section_patches::{edit_cap, NativeCapSelection};
    use solidcraft_trivariate::nurbs_body::NurbsBody;
    let (sketch, _) = spline_hole_sketch();
    let loaded =
        NurbsBody::from_json(&section_patches::native_body(&sketch).unwrap().to_json()).unwrap();
    for r in &loaded.boundary_regions {
        println!(
            "{} {} {:?} {}",
            r.feature, r.region.parent_id, r.region.axis, r.lineage
        );
    }
    for p in &loaded.parents {
        println!("{} deg {:?} shape {:?}", p.id, p.degrees, p.shape);
    }
    let feature = Some(wall_feature(&loaded, "sk-hole1-op").0);
    println!("feature {feature:?}");
    if let Some(feature) = feature {
        for (operation, upper) in [("chamfer", true), ("fillet", true)] {
            let op = cap("x", upper, operation, 1, 1).operation;
            let r = edit_cap(
                &loaded,
                &NativeCapSelection {
                    wall_feature: feature.clone(),
                    upper,
                },
                op,
            );
            println!(
                "{operation} {upper}: {:?}",
                r.map(|e| (e.changed, e.certified_cells))
            );
        }
    }
}

#[test]
#[ignore = "diagnostic"]
fn print_native_two_fillets_one_cap() {
    use section_patches::{edit_cap, NativeCapSelection};
    use solidcraft_trivariate::nurbs_body::NurbsBody;
    let recipe = corpus::recipe(&corpus::Spec {
        id: "one-cap".into(),
        outline: corpus::Outline::Rectangle,
        unit: 1,
        height: 8,
        holes: vec![corpus::Hole::Circle],
        pocket: None,
    });
    let loaded =
        NurbsBody::from_json(&section_patches::native_body(&recipe).unwrap().to_json()).unwrap();
    let (hole, _) = wall_feature(&loaded, "hole0-op");
    let (outline, _) = wall_feature(&loaded, "one-cap-op");
    for (no, nh) in [(3, 1), (1, 1), (2, 2), (1, 3), (2, 1)] {
        let h = section_patches::native_body_capped_reported(
            &recipe,
            &[
                cap("one-cap-outline", true, "fillet", no, 2),
                cap("hole0", true, "fillet", nh, 2),
            ],
        )
        .map(|c| (c.variant, c.on_base_plan));
        let sel = |f: &String| NativeCapSelection {
            wall_feature: f.clone(),
            upper: true,
        };
        let a = edit_cap(
            &loaded,
            &sel(&outline),
            cap("x", true, "fillet", no, 2).operation,
        )
        .and_then(|e| {
            edit_cap(
                &e.body,
                &sel(&hole),
                cap("x", true, "fillet", nh, 2).operation,
            )
        })
        .map(|_| ());
        let b = edit_cap(
            &loaded,
            &sel(&hole),
            cap("x", true, "fillet", nh, 2).operation,
        )
        .and_then(|e| {
            edit_cap(
                &e.body,
                &sel(&outline),
                cap("x", true, "fillet", no, 2).operation,
            )
        })
        .map(|_| ());
        println!("outline {no}/2 hole {nh}/2: history {h:?}; native outline-first {a:?} hole-first {b:?}");
    }
}

#[test]
#[ignore = "diagnostic"]
fn print_owner_native_edits() {
    use section_patches::{edit_cap, NativeCapSelection};
    let path = std::env::var("PATCH_HISTORY").unwrap();
    let json = solidcraft_trivariate::json::parse(&std::fs::read_to_string(path).unwrap()).unwrap();
    let h = section_patches::SectionHistory::from_json(&json).unwrap();
    let base = h.body().unwrap();
    let ops: std::collections::BTreeSet<String> = base
        .boundary_regions
        .iter()
        .filter_map(|r| {
            r.lineage
                .field("operation_id")
                .ok()?
                .text()
                .ok()
                .map(str::to_owned)
        })
        .collect();
    println!("operations {ops:?}; parents {}", base.parents.len());
    let (outline, _) = wall_feature(&base, "sketch3-op");
    let (hole, _) = wall_feature(&base, "sketch3-hole1-op");
    let sel = |f: &String| NativeCapSelection {
        wall_feature: f.clone(),
        upper: true,
    };
    let v0 = body_volume(&base);
    for (first, second, label) in [
        (
            (&hole, "fillet", 2),
            (&outline, "chamfer", 1),
            "fillet 2 spline, chamfer 1 outline",
        ),
        (
            (&outline, "chamfer", 1),
            (&hole, "fillet", 2),
            "chamfer 1 outline, fillet 2 spline",
        ),
        (
            (&hole, "fillet", 2),
            (&outline, "chamfer", 6),
            "fillet 2 spline, chamfer 6 outline",
        ),
        (
            (&outline, "chamfer", 3),
            (&hole, "fillet", 1),
            "chamfer 3 outline, fillet 1 spline",
        ),
    ] {
        let t = std::time::Instant::now();
        let a = edit_cap(
            &base,
            &sel(first.0),
            cap("x", true, first.1, first.2, 1).operation,
        );
        let t1 = t.elapsed();
        let b = a.as_ref().map_err(|e| *e).and_then(|e| {
            edit_cap(
                &e.body,
                &sel(second.0),
                cap("x", true, second.1, second.2, 1).operation,
            )
        });
        println!(
            "{label}: first {:?} ({t1:?}), second {:?} ({:?})",
            a.as_ref().map(|e| v0 - body_volume(&e.body)),
            b.as_ref().map(|e| v0 - body_volume(&e.body)),
            t.elapsed() - t1
        );
    }
}

#[test]
#[ignore = "diagnostic"]
fn print_interface_mismatch() {
    use section_patches::{edit_cap, NativeCapSelection};
    let recipe = corpus::recipe(&corpus::Spec {
        id: "persist".into(),
        outline: corpus::Outline::Rectangle,
        unit: 1,
        height: 8,
        holes: vec![corpus::Hole::Circle, corpus::Hole::Square],
        pocket: None,
    });
    let base = section_patches::native_body(&recipe).unwrap();
    let sel = |f: &str| NativeCapSelection {
        wall_feature: f.into(),
        upper: true,
    };
    for p in base
        .parents
        .iter()
        .filter(|p| p.id == "patch6_layer0" || p.id == "patch7_layer0")
    {
        println!("{} deg {:?} shape {:?}", p.id, p.degrees, p.shape);
        let (nu, nv, nw) = (p.shape[0], p.shape[1], p.shape[2]);
        if p.id == "patch6_layer0" {
            for j in 0..nv {
                println!(
                    "  side u=1 j{j}: {:?}",
                    p.controls[((nu - 1) * nv + j) * nw]
                );
            }
        } else {
            for i in 0..nu {
                println!("  side v=1 i{i}: {:?}", p.controls[(i * nv + nv - 1) * nw]);
            }
        }
    }
    for (a, b) in [
        ("feature/hole0/wall", "outer/persist-outline"),
        ("outer/persist-outline", "feature/hole0/wall"),
        ("feature/hole1/wall", "outer/persist-outline"),
    ] {
        for kind in ["fillet", "chamfer"] {
            println!(
                "{a} alone {kind}: {:?}",
                edit_cap(&base, &sel(a), cap("x", true, kind, 1, 1).operation).map(|e| e.changed)
            );
        }
        let Ok(one) = edit_cap(&base, &sel(a), cap("x", true, "fillet", 1, 1).operation) else {
            continue;
        };
        let two = edit_cap(
            &one.body,
            &sel(b),
            cap("x", true, "chamfer", 1, 1).operation,
        );
        println!("{a} then {b}: {:?}", two.as_ref().map(|_| ()));
        if two.is_err() {
            // Rebuild without validation to find the interface.
            println!("first changed {:?}", one.changed);
        }
    }
}

#[test]
#[ignore = "diagnostic"]
fn time_owner_fallback() {
    use section_patches::NativeFeature;
    let path = std::env::var("PATCH_HISTORY").unwrap();
    let json = solidcraft_trivariate::json::parse(&std::fs::read_to_string(path).unwrap()).unwrap();
    let recipe = json.field("base").unwrap().clone();
    let t = std::time::Instant::now();
    let mut f = NativeFeature::new("t".into(), recipe.clone()).unwrap();
    println!("base {:?}", t.elapsed());
    let t = std::time::Instant::now();
    f.cap_edit(
        "sketch3-outline",
        true,
        cap("x", true, "chamfer", 1, 1).operation,
    )
    .unwrap();
    println!("chamfer native {:?}", t.elapsed());
    let t = std::time::Instant::now();
    let r = section_patches::edit_cap(
        f.body(),
        &section_patches::NativeCapSelection {
            wall_feature: "feature/sketch3-hole1/wall".into(),
            upper: true,
        },
        cap("x", true, "fillet", 2, 1).operation,
    );
    println!(
        "native fillet attempt {:?}: {:?}",
        t.elapsed(),
        r.map(|_| ())
    );
    for v in 0..4 {
        let t = std::time::Instant::now();
        let r = section_patches::native_body_capped_reported(
            &recipe,
            &[
                cap("sketch3-outline", true, "chamfer", 1, 1),
                cap("sketch3-hole1", true, "fillet", 2, 1),
            ],
        );
        println!(
            "rebuild (all variants) {:?}: {:?}",
            t.elapsed(),
            r.map(|c| (c.variant, c.on_base_plan))
        );
        let _ = v;
        break;
    }
}

#[test]
fn native_feature_uuids_are_unique_in_one_companion_directory() {
    use std::collections::HashSet;
    // Independent features with the same seed (same definition and host
    // timeline) get different UUIDs once the first one is claimed; the
    // allocation is deterministic for a given set of claims.
    let mut claims: HashSet<String> = HashSet::new();
    let mut uuids = Vec::new();
    for _ in 0..5 {
        let uuid = section_patches::allocate_uuid(b"recipe|timeline", |p| claims.contains(p));
        assert!(claims.insert(section_patches::identity_path(&uuid)));
        uuids.push(uuid);
    }
    assert_eq!(uuids.iter().collect::<HashSet<_>>().len(), 5);
    assert_eq!(uuids[0], section_patches::derived_uuid(b"recipe|timeline"));
    for uuid in &uuids {
        // RFC 9562 version 8 layout, variant 10.
        assert_eq!(uuid.len(), 36);
        assert_eq!(&uuid[14..15], "8");
        assert!(matches!(&uuid[19..20], "8" | "9" | "a" | "b"));
    }
    let again: Vec<String> = {
        let mut seen: HashSet<String> = HashSet::new();
        (0..5)
            .map(|_| {
                let u = section_patches::allocate_uuid(b"recipe|timeline", |p| seen.contains(p));
                seen.insert(section_patches::identity_path(&u));
                u
            })
            .collect()
    };
    assert_eq!(again, uuids);
    let claim = section_patches::identity_json(&uuids[1]);
    assert!(claim.contains(section_patches::IDENTITY_SCHEMA) && claim.contains(&uuids[1]));
}

#[test]
#[ignore = "diagnostic"]
fn time_sidecar_and_step() {
    // PATCH_REVISION = a stored native feature revision.
    let path = std::env::var("PATCH_REVISION").unwrap();
    let text = std::fs::read_to_string(&path).unwrap();
    let digest = solidcraft_trivariate::digest::sha256_hex(text.as_bytes());
    let t = std::time::Instant::now();
    let json = solidcraft_trivariate::json::parse(&text).unwrap();
    let uuid = json.field("uuid").unwrap().text().unwrap().to_string();
    let reference = section_patches::FeatureReference {
        uuid,
        revision: digest,
        host_feature: None,
    };
    let feature = section_patches::verified_revision(&text, &reference).unwrap();
    println!(
        "load + verify revision ({} bytes): {:?}",
        text.len(),
        t.elapsed()
    );
    let t = std::time::Instant::now();
    let step = feature.body().export_step_split_edges().unwrap();
    println!("STEP export ({} bytes): {:?}", step.len(), t.elapsed());
    let t = std::time::Instant::now();
    let (again, _) = feature.revision();
    println!(
        "revision serialization + digest ({} bytes): {:?}",
        again.len(),
        t.elapsed()
    );
    let t = std::time::Instant::now();
    let _ = feature.pick_resolver().unwrap();
    println!("pick resolver: {:?}", t.elapsed());
}

#[path = "regressions/oblique_cap.rs"]
mod oblique_cap;

#[path = "regressions/curve_cap.rs"]
mod curve_cap;

// A nonconforming capped section already has partial interfaces. Neither
// polynomial refinement nor a shared source line makes it a fitted crossing.
#[test]
fn ordinary_wall_regions_survive_fifty_refinements_and_similarities() {
    use solidcraft_trivariate::constraint_system::Ratio;
    let mut seed = 0x54f3_68d2_u64;
    for i in 0..50 {
        seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1);
        let shift = [
            (seed >> 40) as i64 % 315 - 157,
            (seed >> 24) as i64 % 81 - 40,
        ];
        for (turn, scale, translation) in
            [(0, 1, [0, 0]), (1 + i % 3, 2 + (seed % 4) as i64, shift)]
        {
            // Generate the complete solid at scale so both the pocket
            // intervals and the stock height follow the sketch.
            let holes = moved(
                &corpus::recipe(&corpus::Spec {
                    id: "wall-regions".into(),
                    outline: corpus::Outline::Rectangle,
                    unit: scale,
                    height: 8 * scale,
                    holes: vec![corpus::Hole::Square, corpus::Hole::Square],
                    pocket: None,
                }),
                turn,
                1,
                translation,
            );
            let ops = holes.field("operations").unwrap().items().unwrap();
            let name = |j: usize| ops[j].field("id").unwrap().text().unwrap();
            let mut body = section_patches::native_body_capped(
                &holes,
                &[
                    cap(name(0), true, "fillet", scale.into(), 1),
                    cap(name(1), true, "chamfer", (2 * scale).into(), 1),
                ],
            )
            .unwrap();
            let expected: Vec<_> = body
                .boundary_regions
                .iter()
                .enumerate()
                .filter_map(|(j, r)| (r.region.axis != 2).then_some(j))
                .collect();
            let k = (seed >> 32) as usize % body.parents.len();
            let knot = Ratio::new(1 + i128::from(i), 53).unwrap();
            body.parents[k] = body.parents[k].insert_knot(2, knot, 1).unwrap();
            body.validate_structure().unwrap();
            let saved = body.to_json();
            let visible = body.split_edge_face_regions().unwrap();
            let walls: Vec<_> = visible
                .iter()
                .copied()
                .filter(|&j| body.boundary_regions[j].region.axis != 2)
                .collect();
            assert_eq!(walls, expected);
            assert_eq!(
                body.export_step_split_edges()
                    .unwrap()
                    .matches("ADVANCED_FACE")
                    .count(),
                visible.len()
            );
            assert_eq!(body.to_json(), saved);
        }
    }
}
