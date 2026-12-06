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
