//! Generality sweep of the general embedded-edge path over planner bodies of
//! different topologies. Every sharp design edge of every generated body is
//! requested through `prepare_operand` and `treat_edges` on the prepared
//! native envelope only; no specialized constructor is reachable from that
//! envelope (`edge_ops::request::treat_edges`).
//!
//! The sweep publishes an acceptance rate per edge class. For the classes
//! declared admitted below it asserts: no certificate refusal, size-monotone
//! admission, replacement equal to a direct construction with unchanged
//! parent identities, exact replay and atomic refusal.
use num_rational::BigRational as Q;
use solidcraft_trivariate::{
    edge_ops::{
        self, EdgeOperation, EdgeTreatmentOutcome, EdgeTreatmentRequest, EdgeTreatmentSelection,
        RationalMeasure, RegularityMode, SelectionTarget,
    },
    embedded_edge_census::census,
    embedded_edge_edit::{audit_operand, prepare_operand},
    embedded_edge_prepare::PreparationPolicy,
    interchange,
    json::Json,
    nurbs_body::NurbsBody,
};
use std::collections::{BTreeMap, BTreeSet};
use std::time::Instant;

#[path = "references/edge_generality_corpus.rs"]
mod corpus;

const SEED: u64 = 0x6e0d_2026_1204;

/// Classes for which the general path claims coverage. A class is a geometric
/// edge kind, straightness, turn and the role of its wall face.
fn admitted(class: &str) -> bool {
    matches!(
        class,
        "vertical/straight/convex/outer"
            | "vertical/straight/reentrant/outer"
            | "vertical/straight/reentrant/hole"
    )
}

#[derive(Clone, Debug)]
struct Edge {
    pair: [String; 2],
    piece: usize,
    class: String,
    q: Vec<usize>,
}

fn role(name: &str) -> String {
    solidcraft_trivariate::json::parse(name)
        .ok()
        .and_then(|j| j.items().ok()?.get(1)?.text().ok().map(str::to_owned))
        .unwrap_or_else(|| "?".into())
}

fn wall_kind(roles: &[String; 2]) -> &'static str {
    let wall = roles
        .iter()
        .find(|r| !matches!(r.as_str(), "cap_start" | "cap_end" | "pocket_floor"))
        .unwrap_or(&roles[0]);
    match wall.as_str() {
        "lateral" => "outer",
        "through_wall" | "bore_wall" => "hole",
        "pocket_wall" => "pocket",
        _ => "other",
    }
}

fn edges(source: &Json) -> Vec<Edge> {
    let report = census(source).expect("census of a planner body");
    let mut out = Vec::new();
    for chain in report.field("chains").unwrap().items().unwrap() {
        let pair: [String; 2] = chain
            .field("design_faces")
            .unwrap()
            .items()
            .unwrap()
            .iter()
            .map(|v| v.text().unwrap().to_owned())
            .collect::<Vec<_>>()
            .try_into()
            .unwrap();
        let roles = pair.clone().map(|n| role(&n));
        let segments = chain.field("segments").unwrap().items().unwrap();
        let field = |key: &str| {
            segments
                .iter()
                .map(|s| s.field(key).unwrap().text().unwrap().to_owned())
                .collect::<BTreeSet<_>>()
        };
        let shape = if field("curve").contains("curved") {
            "curved"
        } else {
            "straight"
        };
        let turns = field("dihedral");
        let turn = if turns.len() == 1 {
            turns.into_iter().next().unwrap()
        } else {
            "mixed".into()
        };
        let kind = match chain.field("class").unwrap().text().unwrap() {
            "V" => "vertical",
            "C" => "cap",
            "F" => "floor",
            _ => "other",
        };
        out.push(Edge {
            pair,
            piece: chain.field("piece_index").unwrap().number().unwrap(),
            class: format!("{kind}/{shape}/{turn}/{}", wall_kind(&roles)),
            q: segments
                .iter()
                .map(|s| s.field("q").unwrap().number().unwrap())
                .collect(),
        });
    }
    out
}

fn measure(v: &Q) -> RationalMeasure {
    use num_traits::ToPrimitive;
    RationalMeasure {
        numerator: v.numer().to_i128().unwrap(),
        denominator: v.denom().to_i128().unwrap(),
    }
}

fn operations(size: &Q) -> [(&'static str, EdgeOperation); 4] {
    let twice = size * Q::from_integer(2.into());
    [
        (
            "fillet",
            EdgeOperation::Fillet {
                radius_mm: measure(size),
            },
        ),
        (
            "chamfer(s,s)",
            EdgeOperation::Chamfer {
                setback_first_mm: measure(size),
                setback_second_mm: measure(size),
            },
        ),
        (
            "chamfer(s,2s)",
            EdgeOperation::Chamfer {
                setback_first_mm: measure(size),
                setback_second_mm: measure(&twice),
            },
        ),
        (
            "chamfer(2s,s)",
            EdgeOperation::Chamfer {
                setback_first_mm: measure(&twice),
                setback_second_mm: measure(size),
            },
        ),
    ]
}

fn request(model: &Json, edge: &Edge, operation: EdgeOperation) -> EdgeTreatmentRequest {
    EdgeTreatmentRequest {
        operand: model.clone(),
        selection: EdgeTreatmentSelection {
            target: SelectionTarget::Edge {
                adjacent_design_faces: edge.pair.clone(),
                piece_index: edge.piece,
            },
            include_tangent_chain: Some(false),
        },
        operation,
        regularity: RegularityMode::Geometric,
        approximation_override_mm: None,
    }
}

/// Every refusal must return the byte-identical input envelope.
fn apply(model: &Json, edge: &Edge, operation: EdgeOperation) -> Result<Json, String> {
    match edge_ops::treat_edges(request(model, edge, operation)) {
        EdgeTreatmentOutcome::Accepted { model, .. } => Ok(model),
        EdgeTreatmentOutcome::Refused {
            code,
            previous_model,
            ..
        } => {
            assert_eq!(
                previous_model, *model,
                "refusal changed the native envelope"
            );
            Err(format!("{code:?}"))
        }
    }
}

fn body(model: &Json) -> NurbsBody {
    NurbsBody::from_json(model.field("body").unwrap()).unwrap()
}

fn ids(body: &NurbsBody) -> Vec<String> {
    body.parents.iter().map(|p| p.id.clone()).collect()
}

#[derive(Default)]
struct Tally {
    edges: usize,
    requests: usize,
    accepted: usize,
    refusals: BTreeMap<String, usize>,
    /// q per segment in the source census (before preparation).
    q: BTreeMap<usize, usize>,
    /// Structure after preparation, per edge: `q2` when every segment is an
    /// interior crease knot of a fold parent, `unprepared` otherwise.
    prepared: BTreeMap<String, usize>,
}

impl Tally {
    fn merge(&mut self, other: &Tally) {
        self.edges += other.edges;
        self.requests += other.requests;
        self.accepted += other.accepted;
        for (k, v) in &other.refusals {
            *self.refusals.entry(k.clone()).or_default() += v;
        }
        for (k, v) in &other.q {
            *self.q.entry(*k).or_default() += v;
        }
        for (k, v) in &other.prepared {
            *self.prepared.entry(k.clone()).or_default() += v;
        }
    }

    /// One tab-separated log record; maps are `key=value` lists joined by `;`.
    fn encode(&self, body: &str, class: &str) -> String {
        let map = |m: Vec<(String, usize)>| {
            m.into_iter()
                .map(|(k, v)| format!("{k}={v}"))
                .collect::<Vec<_>>()
                .join(";")
        };
        format!(
            "{body}\t{class}\t{}\t{}\t{}\t{}\t{}\t{}",
            self.edges,
            self.requests,
            self.accepted,
            map(self.q.iter().map(|(k, v)| (k.to_string(), *v)).collect()),
            map(self.prepared.iter().map(|(k, v)| (k.clone(), *v)).collect()),
            map(self.refusals.iter().map(|(k, v)| (k.clone(), *v)).collect()),
        )
    }

    fn decode(fields: &[&str]) -> Tally {
        let map = |text: &str| -> Vec<(String, usize)> {
            text.split(';')
                .filter(|item| !item.is_empty())
                .map(|item| {
                    let (k, v) = item.rsplit_once('=').unwrap();
                    (k.to_owned(), v.parse().unwrap())
                })
                .collect()
        };
        Tally {
            edges: fields[0].parse().unwrap(),
            requests: fields[1].parse().unwrap(),
            accepted: fields[2].parse().unwrap(),
            q: map(fields[3])
                .into_iter()
                .map(|(k, v)| (k.parse().unwrap(), v))
                .collect(),
            prepared: map(fields[4]).into_iter().collect(),
            refusals: map(fields[5]).into_iter().collect(),
        }
    }
}

/// Structural q after preparation: the design edge is a prepared embedded
/// edge whose every fold segment has its crease at an interior knot of the
/// crease axis of an existing parent (two incident spans).
fn prepared_q2(baseline: &NurbsBody, edge: &Edge) -> bool {
    let key = |pair: &[String; 2]| {
        let mut pair = pair.clone();
        pair.sort();
        pair
    };
    let Some(prepared) = baseline
        .embedded_edges
        .iter()
        .find(|e| key(&e.adjacent_design_faces) == key(&edge.pair) && e.piece_index == edge.piece)
    else {
        return false;
    };
    !prepared.segments.is_empty()
        && prepared.segments.iter().all(|segment| {
            baseline.parent(&segment.parent_id).is_ok_and(|parent| {
                let knots = &parent.knots[segment.crease_axis];
                let (first, last) = (knots.first().unwrap(), knots.last().unwrap());
                *first < segment.crease && segment.crease < *last && knots.contains(&segment.crease)
            })
        })
}

struct Sweep {
    sizes: Vec<Q>,
    /// Edges per (body, class); `None` means every edge.
    per_class_limit: Option<usize>,
    tallies: BTreeMap<String, Tally>,
    bodies: Vec<String>,
    prepared_parent_counts: Vec<usize>,
    /// Incremental per-body log; a completed body is never recomputed when
    /// the sweep is resumed.
    log: std::path::PathBuf,
}

impl Sweep {
    fn refuse_all(&mut self, edge: &Edge, code: &str) {
        let tally = self.tallies.entry(edge.class.clone()).or_default();
        tally.edges += 1;
        let n = 4 * if admitted(&edge.class) {
            self.sizes.len()
        } else {
            1
        };
        tally.requests += n;
        *tally.refusals.entry(code.into()).or_default() += n;
    }

    fn body(&mut self, spec: &corpus::Spec) {
        let start = Instant::now();
        let global = std::mem::take(&mut self.tallies);
        let parents_before = self.prepared_parent_counts.len();
        self.body_inner(spec);
        let local = std::mem::replace(&mut self.tallies, global);
        if let Some(last) = self.bodies.last_mut() {
            *last += &format!(" ({:.1} s)", start.elapsed().as_secs_f64());
        }
        let mut record = String::new();
        for (class, tally) in &local {
            record += &format!("{}\n", tally.encode(&spec.id, class));
            self.tallies.entry(class.clone()).or_default().merge(tally);
        }
        let parents = self.prepared_parent_counts[parents_before..]
            .first()
            .map_or("-".into(), usize::to_string);
        record += &format!(
            "#done\t{}\t{parents}\t{}\n",
            spec.id,
            self.bodies.last().unwrap()
        );
        use std::io::Write;
        std::fs::OpenOptions::new()
            .create(true)
            .append(true)
            .open(&self.log)
            .unwrap()
            .write_all(record.as_bytes())
            .unwrap();
    }

    /// Reload the completed bodies of an interrupted run.
    fn resume(&mut self) -> BTreeSet<String> {
        let Ok(text) = std::fs::read_to_string(&self.log) else {
            return BTreeSet::new();
        };
        let mut done = BTreeSet::new();
        let mut pending = Vec::new();
        for line in text.lines() {
            let fields = line.split('\t').collect::<Vec<_>>();
            if fields[0] == "#done" {
                done.insert(fields[1].to_owned());
                if let Ok(n) = fields[2].parse() {
                    self.prepared_parent_counts.push(n);
                }
                self.bodies.push(format!("{} [resumed]", fields[3]));
                for (class, tally) in pending.drain(..) {
                    self.tallies
                        .entry(class)
                        .or_insert_with(Tally::default)
                        .merge(&tally);
                }
            } else {
                pending.push((fields[1].to_owned(), Tally::decode(&fields[2..])));
            }
        }
        done
    }

    fn body_inner(&mut self, spec: &corpus::Spec) {
        let source = match interchange::build(&corpus::recipe(spec)) {
            Ok(source) => source,
            Err(error) => {
                self.bodies
                    .push(format!("{}: build refused: {error:?}", spec.id));
                return;
            }
        };
        let all = edges(&source);
        let unit = Q::from_integer(spec.unit.into());
        let prepared = prepare_operand(&source, &PreparationPolicy::default());
        let mut seen = BTreeMap::<String, usize>::new();
        let selected = all
            .iter()
            .filter(|e| {
                let n = seen.entry(e.class.clone()).or_default();
                *n += 1;
                self.per_class_limit.map_or(true, |limit| *n <= limit)
            })
            .cloned()
            .collect::<Vec<_>>();
        for edge in &all {
            for q in &edge.q {
                *self
                    .tallies
                    .entry(edge.class.clone())
                    .or_default()
                    .q
                    .entry(*q)
                    .or_default() += 1;
            }
        }
        let prepared_state = |baseline: Option<&NurbsBody>, edge: &Edge| match baseline {
            Some(baseline) if prepared_q2(baseline, edge) => "q2",
            _ => "unprepared",
        };
        if let Err(_) = &prepared {
            for edge in &all {
                *self
                    .tallies
                    .entry(edge.class.clone())
                    .or_default()
                    .prepared
                    .entry(prepared_state(None, edge).into())
                    .or_default() += 1;
            }
        }
        let (prepared, _) = match prepared {
            Ok(prepared) => prepared,
            Err(error) => {
                let reason = error
                    .details
                    .explanation
                    .rsplit("refused: ")
                    .next()
                    .unwrap_or("")
                    .split('(')
                    .take(2)
                    .collect::<Vec<_>>()
                    .join("(");
                let code = format!("Preparation::{:?}::{reason}", error.code);
                self.bodies.push(format!(
                    "{}: {} source parents, preparation refused: {error:?}",
                    spec.id,
                    NurbsBody::from_legacy(&source)
                        .map(|b| b.parents.len())
                        .unwrap_or(0)
                ));
                for edge in &selected {
                    self.refuse_all(edge, &code);
                }
                return;
            }
        };
        let baseline = body(&prepared);
        for edge in &all {
            let state = prepared_state(Some(&baseline), edge);
            // Preparation must give q = 2 to every edge of an admitted class.
            assert!(
                !admitted(&edge.class) || state == "q2",
                "{}: admitted edge {:?} piece {} is not prepared with q = 2",
                spec.id,
                edge.pair,
                edge.piece
            );
            *self
                .tallies
                .entry(edge.class.clone())
                .or_default()
                .prepared
                .entry(state.into())
                .or_default() += 1;
        }
        self.prepared_parent_counts.push(baseline.parents.len());
        self.bodies.push(format!(
            "{}: {} prepared parents, {} sharp edges, {} prepared edges",
            spec.id,
            baseline.parents.len(),
            all.len(),
            baseline.embedded_edges.len()
        ));
        for edge in &selected {
            self.edge(spec, &prepared, &baseline, edge, &unit);
        }
    }

    fn edge(
        &mut self,
        spec: &corpus::Spec,
        prepared: &Json,
        baseline: &NurbsBody,
        edge: &Edge,
        unit: &Q,
    ) {
        let admitted = admitted(&edge.class);
        let context = |op: &str, size: &Q| {
            format!(
                "{} {:?} piece {} [{}] {op} at {size}",
                spec.id, edge.pair, edge.piece, edge.class
            )
        };
        // A refusal by class does not depend on the size: unadmitted classes
        // are requested at the smallest size only.
        let sizes = if admitted {
            self.sizes.clone()
        } else {
            self.sizes[..1].to_vec()
        };
        let mut accepted = vec![vec![false; sizes.len()]; 4];
        let mut first_accepted = None;
        let tally = self.tallies.entry(edge.class.clone()).or_default();
        tally.edges += 1;
        for (s, size) in sizes.iter().map(|s| s * unit).enumerate() {
            for (o, (name, operation)) in operations(&size).into_iter().enumerate() {
                let tally = self.tallies.get_mut(&edge.class).unwrap();
                tally.requests += 1;
                match apply(prepared, edge, operation) {
                    Ok(model) => {
                        tally.accepted += 1;
                        accepted[o][s] = true;
                        let after = body(&model);
                        assert_eq!(
                            ids(&after),
                            ids(baseline),
                            "parent identities changed: {}",
                            context(name, &size)
                        );
                        if first_accepted.is_none() {
                            first_accepted = Some((model, operation, size.clone()));
                        }
                    }
                    Err(code) => {
                        *tally.refusals.entry(code.clone()).or_default() += 1;
                        if admitted {
                            assert!(
                                !code.starts_with("Certificate"),
                                "certificate refusal before the size limit: {}: {code}",
                                context(name, &size)
                            );
                        }
                    }
                }
            }
        }
        if !admitted {
            return;
        }
        for (o, row) in accepted.iter().enumerate() {
            assert!(
                row.windows(2).all(|w| w[0] || !w[1]),
                "nonmonotone size admission for {} operation {o}: {row:?}",
                context("", &Q::from_integer(0.into()))
            );
        }
        // Positive obligations: every operation is accepted at the smallest
        // size of the sweep. The sizes are chosen small enough for the
        // preparation allocation of the corpus; a refusal here is a finding.
        for (o, (name, _)) in operations(unit).iter().enumerate() {
            assert!(
                accepted[o][0],
                "admitted edge refused {name} at the smallest size: {}",
                context(name, &(&sizes[0] * unit))
            );
        }
        let (model, _, size) = first_accepted.expect("an accepted treatment");
        // Exact replay of the accepted envelope.
        assert_eq!(
            audit_operand(&model).unwrap(),
            body(&model),
            "replay: {}",
            context("", &size)
        );
        // Replacement at the smallest size is mandatory: chamfer, then
        // fillet, equals the direct fillet on every parent and keeps
        // identities, degrees and lattice sizes.
        let size = &sizes[0] * unit;
        let chamfer = EdgeOperation::Chamfer {
            setback_first_mm: measure(&size),
            setback_second_mm: measure(&size),
        };
        let fillet = EdgeOperation::Fillet {
            radius_mm: measure(&size),
        };
        let first = apply(prepared, edge, chamfer).unwrap_or_else(|code| {
            panic!(
                "chamfer for replacement: {code}: {}",
                context("chamfer", &size)
            )
        });
        let direct = apply(prepared, edge, fillet)
            .unwrap_or_else(|code| panic!("direct fillet: {code}: {}", context("fillet", &size)));
        let replaced = apply(&first, edge, fillet)
            .unwrap_or_else(|code| panic!("replacement: {code}: {}", context("fillet", &size)));
        let (first, replaced, direct) = (body(&first), body(&replaced), body(&direct));
        assert_eq!(ids(&replaced), ids(baseline));
        assert_eq!(
            replaced.parents,
            direct.parents,
            "replacement differs from direct construction: {}",
            context("fillet", &size)
        );
        for (a, b) in first.parents.iter().zip(&replaced.parents) {
            assert_eq!(a.degrees, b.degrees);
            assert_eq!(a.shape, b.shape);
        }
        // Atomic refusal of an oversized request.
        let huge = Q::from_integer(10_000.into()) * unit;
        assert!(apply(
            prepared,
            edge,
            EdgeOperation::Chamfer {
                setback_first_mm: measure(&huge),
                setback_second_mm: measure(&huge),
            }
        )
        .is_err());
    }

    fn report(&self) -> String {
        let mut out = String::from(
            "class | edges | q before preparation (segments) | after preparation (edges) | requests | accepted | rate | refusals\n",
        );
        for (class, t) in &self.tallies {
            out += &format!(
                "{class} | {} | {:?} | {:?} | {} | {} | {:.1}% | {:?}{}\n",
                t.edges,
                t.q,
                t.prepared,
                t.requests,
                t.accepted,
                if t.requests == 0 {
                    0.0
                } else {
                    100.0 * t.accepted as f64 / t.requests as f64
                },
                t.refusals,
                if admitted(class) { " (admitted)" } else { "" }
            );
        }
        out
    }
}

fn run(cases: &[usize], sizes: &[(i64, i64)], per_class_limit: Option<usize>, label: &str) {
    let start = Instant::now();
    let mut sweep = Sweep {
        sizes: sizes
            .iter()
            .map(|&(n, d)| Q::new(n.into(), d.into()))
            .collect(),
        per_class_limit,
        tallies: BTreeMap::new(),
        bodies: Vec::new(),
        prepared_parent_counts: Vec::new(),
        log: std::path::Path::new("build/edge-generality").join(format!("{label}.log")),
    };
    std::fs::create_dir_all("build/edge-generality").unwrap();
    // EDGE_SWEEP_RESUME=1 continues an interrupted run from its log;
    // otherwise the log restarts.
    let done = if std::env::var_os("EDGE_SWEEP_RESUME").is_some() {
        sweep.resume()
    } else {
        let _ = std::fs::remove_file(&sweep.log);
        BTreeSet::new()
    };
    for &case in cases {
        let spec = corpus::spec(case, SEED);
        if !done.contains(&spec.id) {
            sweep.body(&spec);
        }
    }
    let report = format!(
        "{}\n{}\nprepared parent counts: {:?}\nelapsed: {:.1} s\n",
        sweep.bodies.join("\n"),
        sweep.report(),
        sweep.prepared_parent_counts,
        start.elapsed().as_secs_f64()
    );
    println!("{report}");
    std::fs::write(
        std::path::Path::new("build/edge-generality").join(format!("{label}.txt")),
        &report,
    )
    .unwrap();
    // A sweep that refuses everything proves nothing: every admitted class
    // present in the corpus must have accepted requests.
    for (class, tally) in &sweep.tallies {
        if admitted(class) && tally.edges > 0 {
            assert!(
                tally.accepted > 0,
                "admitted class {class} accepted nothing"
            );
        }
    }
    assert!(
        sweep.prepared_parent_counts.iter().any(|&n| n > 1),
        "the corpus must contain multi-parent bodies"
    );
}

/// T2: two multi-parent topologies (reentrant L outline, and the same outline
/// with a through square hole), one edge per class, two sizes.
#[test]
fn edge_generality_sweep_t2() {
    run(&[3, 9], &[(1, 16), (1, 1)], Some(1), "t2");
}

/// T3: the seeded corpus, every sharp edge, five sizes for admitted classes.
#[test]
#[ignore = "complete generality sweep (T3)"]
fn edge_generality_sweep_full() {
    let cases = (0..24).collect::<Vec<_>>();
    run(
        &cases,
        &[(1, 64), (1, 16), (1, 4), (1, 1), (4, 1)],
        None,
        "full",
    );
}

/// Corpus inventory: topology, parent counts and sharp-edge census by class.
#[test]
fn edge_generality_corpus_inventory() {
    for case in 0..24 {
        let spec = corpus::spec(case, SEED);
        let source = interchange::build(&corpus::recipe(&spec));
        match source {
            Ok(source) => {
                let census = edges(&source);
                let mut classes = BTreeMap::<String, usize>::new();
                for e in &census {
                    *classes.entry(e.class.clone()).or_default() += 1;
                }
                let prepared = prepare_operand(&source, &PreparationPolicy::default());
                println!(
                    "{spec:?}\n  source parents {}; prepared {}; classes {classes:?}",
                    NurbsBody::from_legacy(&source)
                        .map(|b| b.parents.len())
                        .unwrap_or(0),
                    match &prepared {
                        Ok((m, _)) => format!("{} parents", body(m).parents.len()),
                        Err(e) => format!("refused {e:?}"),
                    }
                );
            }
            Err(e) => println!("{spec:?}\n  build refused {e:?}"),
        }
    }
}
