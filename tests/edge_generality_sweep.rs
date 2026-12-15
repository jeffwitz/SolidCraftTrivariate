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
    embedded_edge_edit::{audit_operand, prepare_operand, AuthenticatedEdgeSession},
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

/// The same native construction and certificates as `treat_edges`, on an
/// operand authenticated once per body instead of replayed per request. The
/// public entry is still exercised on every edge (replay, replacement and
/// atomic refusal below).
fn apply_in(
    session: &AuthenticatedEdgeSession,
    model: &Json,
    edge: &Edge,
    operation: EdgeOperation,
) -> Result<Json, String> {
    session
        .clone()
        .construct(&request(model, edge, operation))
        .map(|(model, _)| model)
        .map_err(|failure| {
            if std::env::var_os("EDGE_SESSION_DEBUG").is_some() {
                eprintln!(
                    "SESSION {:?}: {}",
                    failure.code, failure.details.explanation
                );
            }
            format!("{:?}", failure.code)
        })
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

static LOG_LOCK: std::sync::Mutex<()> = std::sync::Mutex::new(());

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
    /// Violated obligations, collected so that one run lists every failing
    /// geometry; the sweep fails at the end if any is present.
    violations: Vec<String>,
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
        let violations_before = self.violations.len();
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
        for violation in &self.violations[violations_before..] {
            record += &format!(
                "#fail\t{}\t{}\n",
                spec.id,
                violation.replace(['\t', '\n'], " ")
            );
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
        // Whole-body records, one writer at a time when bodies run in parallel.
        let _guard = LOG_LOCK.lock().unwrap();
        std::fs::OpenOptions::new()
            .create(true)
            .append(true)
            .open(&self.log)
            .unwrap()
            .write_all(record.as_bytes())
            .unwrap();
    }

    /// A worker-local sweep with the same configuration and empty results.
    fn worker(&self) -> Sweep {
        Sweep {
            sizes: self.sizes.clone(),
            per_class_limit: self.per_class_limit,
            tallies: BTreeMap::new(),
            bodies: Vec::new(),
            prepared_parent_counts: Vec::new(),
            log: self.log.clone(),
            violations: Vec::new(),
        }
    }

    fn absorb(&mut self, other: Sweep) {
        for (class, tally) in &other.tallies {
            self.tallies.entry(class.clone()).or_default().merge(tally);
        }
        self.bodies.extend(other.bodies);
        self.prepared_parent_counts
            .extend(other.prepared_parent_counts);
        self.violations.extend(other.violations);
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
            if fields[0] == "#fingerprint" {
                continue;
            }
            if fields[0] == "#fail" {
                self.violations.push(fields[2].to_owned());
                continue;
            }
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
                self.violations
                    .push(format!("{}: planner build refused: {error:?}", spec.id));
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
                // Every corpus body prepares since the free collar; a refusal
                // is a regression of the preparation capability.
                self.violations
                    .push(format!("{}: preparation refused: {code}", spec.id));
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
            if admitted(&edge.class) && state != "q2" {
                self.violations.push(format!(
                    "{}: admitted edge {:?} piece {} is not prepared with q = 2",
                    spec.id, edge.pair, edge.piece
                ));
            }
            *self
                .tallies
                .entry(edge.class.clone())
                .or_default()
                .prepared
                .entry(state.into())
                .or_default() += 1;
        }
        self.prepared_parent_counts.push(baseline.parents.len());
        let session = AuthenticatedEdgeSession::authenticate(prepared.clone())
            .expect("a prepared operand authenticates");
        self.bodies.push(format!(
            "{}: {} prepared parents, {} sharp edges, {} prepared edges",
            spec.id,
            baseline.parents.len(),
            all.len(),
            baseline.embedded_edges.len()
        ));
        for edge in &selected {
            self.edge(spec, &session, &prepared, &baseline, edge, &unit);
        }
    }

    fn edge(
        &mut self,
        spec: &corpus::Spec,
        session: &AuthenticatedEdgeSession,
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
        let mut violations = Vec::new();
        // The session shortcut must agree with the public entry: one request
        // per edge goes through both and must give the same envelope or code.
        {
            let size = &sizes[0] * unit;
            let operation = EdgeOperation::Fillet {
                radius_mm: measure(&size),
            };
            if apply_in(session, prepared, edge, operation) != apply(prepared, edge, operation) {
                violations.push(format!(
                    "session and public entry disagree: {}",
                    context("fillet", &size)
                ));
            }
        }
        let mut accepted = vec![vec![false; sizes.len()]; 4];
        let mut first_accepted = None;
        let tally = self.tallies.entry(edge.class.clone()).or_default();
        tally.edges += 1;
        for (s, size) in sizes.iter().map(|s| s * unit).enumerate() {
            for (o, (name, operation)) in operations(&size).into_iter().enumerate() {
                let tally = self.tallies.get_mut(&edge.class).unwrap();
                tally.requests += 1;
                match apply_in(session, prepared, edge, operation) {
                    Ok(model) => {
                        tally.accepted += 1;
                        accepted[o][s] = true;
                        if ids(&body(&model)) != ids(baseline) {
                            violations.push(format!(
                                "parent identities changed: {}",
                                context(name, &size)
                            ));
                        }
                        if first_accepted.is_none() {
                            first_accepted = Some((model, size.clone()));
                        }
                    }
                    Err(code) => {
                        *tally.refusals.entry(code.clone()).or_default() += 1;
                        if admitted && code.starts_with("Certificate") {
                            violations.push(format!(
                                "certificate refusal before the size limit: {}: {code}",
                                context(name, &size)
                            ));
                        }
                    }
                }
            }
        }
        if admitted {
            self.admitted_obligations(
                &mut violations,
                &context,
                session,
                prepared,
                baseline,
                edge,
                &accepted,
                first_accepted,
                &(&sizes[0] * unit),
                unit,
            );
        }
        self.violations.extend(violations);
    }

    /// Positive obligations of an admitted edge. Each violation is recorded;
    /// later checks that depend on a failed step are skipped.
    #[allow(clippy::too_many_arguments)]
    fn admitted_obligations(
        &self,
        violations: &mut Vec<String>,
        context: &dyn Fn(&str, &Q) -> String,
        session: &AuthenticatedEdgeSession,
        prepared: &Json,
        baseline: &NurbsBody,
        edge: &Edge,
        accepted: &[Vec<bool>],
        first_accepted: Option<(Json, Q)>,
        smallest: &Q,
        unit: &Q,
    ) {
        for (o, row) in accepted.iter().enumerate() {
            if !row.windows(2).all(|w| w[0] || !w[1]) {
                violations.push(format!(
                    "nonmonotone size admission for operation {o} {row:?}: {}",
                    context("", smallest)
                ));
            }
        }
        // Every operation is accepted at the smallest size of the sweep.
        for (o, (name, _)) in operations(unit).iter().enumerate() {
            if !accepted[o][0] {
                violations.push(format!(
                    "admitted edge refused {name} at the smallest size: {}",
                    context(name, smallest)
                ));
            }
        }
        let Some((model, size)) = first_accepted else {
            violations.push(format!(
                "no accepted treatment: {}",
                context("any", smallest)
            ));
            return;
        };
        // Exact replay of the accepted envelope.
        if audit_operand(&model).ok() != Some(body(&model)) {
            violations.push(format!("replay differs: {}", context("", &size)));
        }
        // Replacement at the smallest size: chamfer, then fillet, equals the
        // direct fillet on every parent and keeps identities, degrees and
        // lattice sizes.
        let size = smallest;
        let chamfer = EdgeOperation::Chamfer {
            setback_first_mm: measure(size),
            setback_second_mm: measure(size),
        };
        let fillet = EdgeOperation::Fillet {
            radius_mm: measure(size),
        };
        match (
            apply_in(session, prepared, edge, chamfer),
            apply_in(session, prepared, edge, fillet),
        ) {
            (Ok(first), Ok(direct)) => match apply(&first, edge, fillet) {
                Ok(replaced) => {
                    let (first, replaced, direct) = (body(&first), body(&replaced), body(&direct));
                    if ids(&replaced) != ids(baseline)
                        || replaced.parents != direct.parents
                        || first
                            .parents
                            .iter()
                            .zip(&replaced.parents)
                            .any(|(a, b)| a.degrees != b.degrees || a.shape != b.shape)
                    {
                        violations.push(format!(
                            "replacement differs from direct construction: {}",
                            context("fillet", size)
                        ));
                    }
                }
                Err(code) => violations.push(format!(
                    "replacement refused {code}: {}",
                    context("fillet", size)
                )),
            },
            (first, direct) => violations.push(format!(
                "replacement not testable (chamfer {:?}, fillet {:?}): {}",
                first.err(),
                direct.err(),
                context("fillet", size)
            )),
        }
        // Atomic refusal of an oversized request (the helper asserts that the
        // refusal returns the byte-identical envelope).
        let huge = Q::from_integer(10_000.into()) * unit;
        if apply(
            prepared,
            edge,
            EdgeOperation::Chamfer {
                setback_first_mm: measure(&huge),
                setback_second_mm: measure(&huge),
            },
        )
        .is_ok()
        {
            violations.push(format!(
                "oversized request accepted: {}",
                context("chamfer", &huge)
            ));
        }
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

/// FNV-1a over the inputs of a sweep: every file under `src/`, this test, its
/// corpus generator, `Cargo.lock`, and the run configuration. A resumed run
/// must have the same fingerprint as the log it continues.
fn fingerprint(configuration: &str) -> String {
    fn files(directory: &std::path::Path, out: &mut Vec<std::path::PathBuf>) {
        for entry in std::fs::read_dir(directory).unwrap() {
            let path = entry.unwrap().path();
            if path.is_dir() {
                files(&path, out);
            } else {
                out.push(path);
            }
        }
    }
    let root = std::path::Path::new(env!("CARGO_MANIFEST_DIR"));
    let mut paths = Vec::new();
    files(&root.join("src"), &mut paths);
    paths.extend(
        [
            "tests/edge_generality_sweep.rs",
            "tests/references/edge_generality_corpus.rs",
            "Cargo.lock",
        ]
        .map(|p| root.join(p)),
    );
    paths.sort();
    let mut hash = 0xcbf2_9ce4_8422_2325_u64;
    let mut feed = |bytes: &[u8]| {
        for byte in bytes {
            hash ^= u64::from(*byte);
            hash = hash.wrapping_mul(0x0100_0000_01b3);
        }
    };
    for path in &paths {
        feed(
            path.strip_prefix(root)
                .unwrap()
                .to_string_lossy()
                .as_bytes(),
        );
        feed(&std::fs::read(path).unwrap());
    }
    feed(configuration.as_bytes());
    format!("{hash:016x}")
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
        violations: Vec::new(),
    };
    std::fs::create_dir_all("build/edge-generality").unwrap();
    // EDGE_SWEEP_RESUME=1 continues an interrupted run from its log;
    // otherwise the log restarts.
    let print = fingerprint(&format!(
        "{label}|{SEED}|{sizes:?}|{per_class_limit:?}|{cases:?}|{:?}",
        PreparationPolicy::default()
    ));
    let header = format!("#fingerprint\t{print}");
    let done = if std::env::var_os("EDGE_SWEEP_RESUME").is_some() {
        let first = std::fs::read_to_string(&sweep.log)
            .ok()
            .and_then(|text| text.lines().next().map(str::to_owned));
        assert_eq!(
            first.as_deref(),
            Some(header.as_str()),
            "the log was produced by other code, corpus or configuration; rerun without EDGE_SWEEP_RESUME"
        );
        sweep.resume()
    } else {
        std::fs::write(&sweep.log, format!("{header}\n")).unwrap();
        BTreeSet::new()
    };
    // Bodies are independent: process them on parallel workers
    // (EDGE_SWEEP_THREADS, default: available parallelism), then merge. The
    // report is sorted so that it does not depend on scheduling.
    let pending = cases
        .iter()
        .map(|&case| corpus::spec(case, SEED))
        .filter(|spec| !done.contains(&spec.id))
        .collect::<Vec<_>>();
    let threads = std::env::var("EDGE_SWEEP_THREADS")
        .ok()
        .and_then(|v| v.parse().ok())
        .unwrap_or_else(|| std::thread::available_parallelism().map_or(1, |n| n.get()))
        .clamp(1, pending.len().max(1));
    let next = std::sync::atomic::AtomicUsize::new(0);
    let merged = std::sync::Mutex::new(sweep);
    std::thread::scope(|scope| {
        for _ in 0..threads {
            scope.spawn(|| loop {
                let index = next.fetch_add(1, std::sync::atomic::Ordering::SeqCst);
                let Some(spec) = pending.get(index) else {
                    break;
                };
                let mut local = merged.lock().unwrap().worker();
                local.body(spec);
                merged.lock().unwrap().absorb(local);
            });
        }
    });
    let mut sweep = merged.into_inner().unwrap();
    sweep.bodies.sort();
    sweep.violations.sort();
    let report = format!(
        "{}\n{}\nprepared parent counts: {:?}\nelapsed: {:.1} s\n",
        sweep.bodies.join("\n"),
        sweep.report(),
        sweep.prepared_parent_counts,
        start.elapsed().as_secs_f64()
    );
    let report = format!(
        "{report}violations ({}):\n{}\n",
        sweep.violations.len(),
        sweep.violations.join("\n")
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
    assert!(
        sweep.violations.is_empty(),
        "{} violated obligations; see build/edge-generality/{label}.txt",
        sweep.violations.len()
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
    // EDGE_SWEEP_CASES=6,13 restricts the run to some cases (development).
    let cases = std::env::var("EDGE_SWEEP_CASES").map_or((0..24).collect::<Vec<_>>(), |v| {
        v.split(',').map(|c| c.parse().unwrap()).collect()
    });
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

/// Timing diagnostic (not a qualification): where one transaction spends its
/// time on a generated body. `EDGE_TIMING_CASE` selects the corpus case.
#[test]
#[ignore = "timing diagnostic"]
fn edge_transaction_timing() {
    use solidcraft_trivariate::embedded_edge_edit::AuthenticatedEdgeSession;
    let case = std::env::var("EDGE_TIMING_CASE").map_or(7, |v| v.parse().unwrap());
    let spec = corpus::spec(case, SEED);
    let t = Instant::now();
    let source = interchange::build(&corpus::recipe(&spec)).unwrap();
    let build = t.elapsed();
    let t = Instant::now();
    let (prepared, _) = prepare_operand(&source, &PreparationPolicy::default()).unwrap();
    let prepare = t.elapsed();
    let unit = Q::from_integer(spec.unit.into());
    let size = Q::new(1.into(), 16.into()) * &unit;
    let operation = EdgeOperation::Fillet {
        radius_mm: measure(&size),
    };
    println!(
        "{}: {} parents; build {:.2} s; prepare {:.2} s",
        spec.id,
        body(&prepared).parents.len(),
        build.as_secs_f64(),
        prepare.as_secs_f64()
    );
    for edge in edges(&source).iter().filter(|e| admitted(&e.class)).take(3) {
        let t = Instant::now();
        let session = AuthenticatedEdgeSession::authenticate(prepared.clone()).unwrap();
        let authenticate = t.elapsed();
        let t = Instant::now();
        let applied = session.apply(request(&prepared, edge, operation)).is_ok();
        let apply = t.elapsed();
        let t = Instant::now();
        let accepted = edge_ops::treat_edges(request(&prepared, edge, operation));
        let total = t.elapsed();
        let t = Instant::now();
        if let EdgeTreatmentOutcome::Accepted { model, .. } = &accepted {
            audit_operand(model).unwrap();
        }
        let audit = t.elapsed();
        println!(
            "  [{}] authenticate {:.2} s; apply {:.2} s ({applied}); treat_edges {:.2} s; audit of result {:.2} s",
            edge.class,
            authenticate.as_secs_f64(),
            apply.as_secs_f64(),
            total.as_secs_f64(),
            audit.as_secs_f64()
        );
    }
}

/// Writes the prepared envelope of selected corpus cases, to compare two
/// revisions byte for byte (`EDGE_DUMP_DIR`, `EDGE_DUMP_CASES`).
#[test]
#[ignore = "regression diagnostic"]
fn dump_prepared_operands() {
    let dir = std::env::var("EDGE_DUMP_DIR").unwrap();
    std::fs::create_dir_all(&dir).unwrap();
    for case in std::env::var("EDGE_DUMP_CASES")
        .unwrap()
        .split(',')
        .map(|c| c.parse::<usize>().unwrap())
    {
        let spec = corpus::spec(case, SEED);
        let recipe = corpus::recipe(&spec);
        std::fs::write(format!("{dir}/{}.recipe.json", spec.id), recipe.to_string()).unwrap();
        let source = interchange::build(&recipe).unwrap();
        let text = match prepare_operand(&source, &PreparationPolicy::default()) {
            Ok((model, _)) => model.to_string(),
            Err(error) => format!("{error:?}"),
        };
        std::fs::write(format!("{dir}/{}.json", spec.id), text).unwrap();
    }
}

/// Diagnostic: refusal codes of the public entry and of a session on the
/// admitted edges of one case (`EDGE_TIMING_CASE`), at one small size.
#[test]
#[ignore = "diagnostic"]
fn compare_session_and_public_entry() {
    let case = std::env::var("EDGE_TIMING_CASE").map_or(6, |v| v.parse().unwrap());
    let spec = corpus::spec(case, SEED);
    let source = interchange::build(&corpus::recipe(&spec)).unwrap();
    let (prepared, _) = prepare_operand(&source, &PreparationPolicy::default()).unwrap();
    let session = AuthenticatedEdgeSession::authenticate(prepared.clone()).unwrap();
    let size = Q::new(1.into(), 64.into()) * Q::from_integer(spec.unit.into());
    for edge in edges(&source).iter().filter(|e| admitted(&e.class)) {
        for (name, operation) in operations(&size) {
            let public = match edge_ops::treat_edges(request(&prepared, edge, operation)) {
                EdgeTreatmentOutcome::Accepted { .. } => "accepted".to_owned(),
                EdgeTreatmentOutcome::Refused { code, details, .. } => {
                    format!(
                        "{code:?}: {}",
                        &details.explanation[..details.explanation.len().min(160)]
                    )
                }
            };
            let private = match apply_in(&session, &prepared, edge, operation) {
                Ok(_) => "accepted".to_owned(),
                Err(code) => code,
            };
            println!(
                "{} {} {name}: public {public} | session {private}",
                edge.class, edge.pair[1]
            );
        }
    }
}

/// Diagnostic: section of the fold parents of hole edges (`EDGE_TIMING_CASE`)
/// and the outcome of every operation at the full-sweep sizes. Inspection only.
#[test]
#[ignore = "diagnostic"]
fn print_reentrant_fold_sections() {
    let case = std::env::var("EDGE_TIMING_CASE").map_or(6, |v| v.parse().unwrap());
    let spec = corpus::spec(case, SEED);
    let source = interchange::build(&corpus::recipe(&spec)).unwrap();
    let (prepared, _) = prepare_operand(&source, &PreparationPolicy::default()).unwrap();
    let baseline = body(&prepared);
    for edge in &baseline.embedded_edges {
        if !edge.adjacent_design_faces[0].contains("hole") {
            continue;
        }
        let parent = baseline.parent(&edge.segments[0].parent_id).unwrap();
        let [_, n1, n2] = parent.shape;
        let point = |u: usize, v: usize| {
            let h = parent.controls[(u * n1 + v) * n2];
            format!(
                "({:.3},{:.3})",
                h[0] as f64 / h[3] as f64,
                h[1] as f64 / h[3] as f64
            )
        };
        let probe = Edge {
            pair: edge.adjacent_design_faces.clone(),
            piece: edge.piece_index,
            class: String::new(),
            q: vec![],
        };
        let mut outcomes = String::new();
        for (n, d) in [(1i64, 64i64), (1, 16), (1, 4), (1, 1), (4, 1)] {
            let size = Q::new(n.into(), d.into()) * Q::from_integer(spec.unit.into());
            outcomes += &format!("\n    {size}:");
            for (name, operation) in operations(&size) {
                let code = apply(&prepared, &probe, operation)
                    .map(|_| "ok".to_owned())
                    .unwrap_or_else(|e| e);
                outcomes += &format!(" {name}={code}");
            }
        }
        println!(
            "{:?}\n  inner {} {} {}\n  outer {} {} {}{}",
            edge.adjacent_design_faces
                .iter()
                .map(|f| f.split(',').last().unwrap().to_owned())
                .collect::<Vec<_>>(),
            point(0, 0),
            point(1, 0),
            point(2, 0),
            point(0, 1),
            point(1, 1),
            point(2, 1),
            outcomes
        );
    }
}

/// Diagnostic: every `ArithmeticOverflow` of the admitted edges of some
/// cases (`EDGE_OVERFLOW_CASES`, default 11,15,18,19) at the full-sweep
/// sizes, with the complete refusal explanation.
#[test]
#[ignore = "diagnostic"]
fn list_arithmetic_overflows() {
    let cases = std::env::var("EDGE_OVERFLOW_CASES").map_or(vec![11, 15, 18, 19], |v| {
        v.split(',').map(|c| c.parse().unwrap()).collect()
    });
    for case in cases {
        let spec = corpus::spec(case, SEED);
        let source = interchange::build(&corpus::recipe(&spec)).unwrap();
        let (prepared, _) = prepare_operand(&source, &PreparationPolicy::default()).unwrap();
        let session = AuthenticatedEdgeSession::authenticate(prepared.clone()).unwrap();
        for edge in edges(&source).iter().filter(|e| admitted(&e.class)) {
            for (n, d) in [(1i64, 64i64), (1, 16), (1, 4), (1, 1), (4, 1)] {
                let size = Q::new(n.into(), d.into()) * Q::from_integer(spec.unit.into());
                for (name, operation) in operations(&size) {
                    if let Err(failure) = session
                        .clone()
                        .construct(&request(&prepared, edge, operation))
                    {
                        if format!("{:?}", failure.code) == "ArithmeticOverflow" {
                            println!(
                                "OVERFLOW {} {:?} {name} {size}: {}",
                                spec.id,
                                edge.pair
                                    .iter()
                                    .map(|f| f.split(',').last().unwrap().to_owned())
                                    .collect::<Vec<_>>(),
                                failure.details.explanation
                            );
                        }
                    }
                }
            }
        }
    }
}

/// Diagnostic: exact section (inner and outer rows at the first axial layer,
/// relative to the crease corner) of the fold parents of a case
/// (`EDGE_TIMING_CASE`), to build corpus-independent regressions.
#[test]
#[ignore = "diagnostic"]
fn print_exact_fold_sections() {
    let case = std::env::var("EDGE_TIMING_CASE").map_or(19, |v| v.parse().unwrap());
    let spec = corpus::spec(case, SEED);
    let source = interchange::build(&corpus::recipe(&spec)).unwrap();
    let (prepared, _) = prepare_operand(&source, &PreparationPolicy::default()).unwrap();
    let baseline = body(&prepared);
    for edge in &baseline.embedded_edges {
        let parent = baseline.parent(&edge.segments[0].parent_id).unwrap();
        let [_, n1, n2] = parent.shape;
        let at = |u: usize, v: usize| {
            let h = parent.controls[(u * n1 + v) * n2];
            [
                Q::new(h[0].into(), h[3].into()),
                Q::new(h[1].into(), h[3].into()),
            ]
        };
        let corner = at(1, 1);
        let rel = |p: [Q; 2]| format!("({}, {})", &p[0] - &corner[0], &p[1] - &corner[1]);
        println!(
            "{:?}\n  inner {} {} {}\n  outer {} {} {}",
            edge.adjacent_design_faces
                .iter()
                .map(|f| f.split(',').last().unwrap().to_owned())
                .collect::<Vec<_>>(),
            rel(at(0, 0)),
            rel(at(1, 0)),
            rel(at(2, 0)),
            rel(at(0, 1)),
            rel(at(1, 1)),
            rel(at(2, 1))
        );
    }
}

/// Diagnostic: the source planner cells incident to a contour vertex
/// (`EDGE_VERTEX=x,y` in source coordinates, `EDGE_TIMING_CASE`), as quads
/// relative to the vertex, with exact corner angles at the vertex.
#[test]
#[ignore = "diagnostic"]
fn print_source_fan_at_vertex() {
    let case = std::env::var("EDGE_TIMING_CASE").map_or(20, |v| v.parse().unwrap());
    let vertex: Vec<Q> = std::env::var("EDGE_VERTEX")
        .unwrap_or_else(|_| "68,12".into())
        .split(',')
        .map(|v| match v.split_once('/') {
            Some((n, d)) => {
                let (n, d): (i64, i64) = (n.parse().unwrap(), d.parse().unwrap());
                Q::new(num_bigint::BigInt::from(n), num_bigint::BigInt::from(d))
            }
            None => Q::from_integer(num_bigint::BigInt::from(v.parse::<i64>().unwrap())),
        })
        .collect();
    let spec = corpus::spec(case, SEED);
    let source = interchange::build(&corpus::recipe(&spec)).unwrap();
    let before = NurbsBody::from_legacy(&source).unwrap();
    let v = [vertex[0].clone(), vertex[1].clone()];
    for parent in &before.parents {
        let [n0, n1, n2] = parent.shape;
        let at = |i: usize, j: usize| {
            let h = parent.controls[(i * n1 + j) * n2];
            [
                Q::new(h[0].into(), h[3].into()),
                Q::new(h[1].into(), h[3].into()),
            ]
        };
        let quad = [at(0, 0), at(n0 - 1, 0), at(n0 - 1, n1 - 1), at(0, n1 - 1)];
        if quad.iter().any(|p| *p == v) {
            let rel = quad
                .iter()
                .map(|p| format!("({}, {})", &p[0] - &v[0], &p[1] - &v[1]))
                .collect::<Vec<_>>();
            println!("{}: {}", parent.id, rel.join(" "));
        }
    }
}

/// Diagnostic: outcome of every operation at a list of sizes on the vertical
/// edges of a case (`EDGE_TIMING_CASE`) whose pair contains `EDGE_FILTER`.
#[test]
#[ignore = "diagnostic"]
fn print_vertical_edge_outcomes() {
    let case = std::env::var("EDGE_TIMING_CASE").map_or(20, |v| v.parse().unwrap());
    let filter = std::env::var("EDGE_FILTER").unwrap_or_default();
    let spec = corpus::spec(case, SEED);
    let source = interchange::build(&corpus::recipe(&spec)).unwrap();
    let (prepared, _) = prepare_operand(&source, &PreparationPolicy::default()).unwrap();
    let session = AuthenticatedEdgeSession::authenticate(prepared.clone()).unwrap();
    for edge in edges(&source)
        .iter()
        .filter(|e| e.class.starts_with("vertical") && e.pair.iter().any(|f| f.contains(&filter)))
    {
        println!(
            "{:?}",
            edge.pair
                .iter()
                .map(|f| f.split(',').last().unwrap().to_owned())
                .collect::<Vec<_>>()
        );
        for (n, d) in [
            (1i64, 64i64),
            (1, 16),
            (1, 8),
            (1, 4),
            (1, 2),
            (3, 4),
            (1, 1),
            (3, 2),
            (2, 1),
        ] {
            let size = Q::new(n.into(), d.into());
            let mut line = format!("  {size} mm:");
            for (name, operation) in operations(&size) {
                let code = session
                    .clone()
                    .construct(&request(&prepared, edge, operation))
                    .map(|_| "ok".to_owned())
                    .unwrap_or_else(|f| format!("{:?}", f.code));
                line += &format!(" {name}={code}");
            }
            println!(
                "{}",
                line.replace("SizeExceedsLocalLimit", "SIZE")
                    .replace("chamfer", "ch")
            );
        }
    }
}

/// Diagnostic: replay audit of the native operands stored in the repository.
#[test]
#[ignore = "diagnostic"]
fn audit_repository_operands() {
    for path in [
        "docs/cad/embedded-edge-operations/final.native.json",
        "docs/cad/embedded-edge-operations/solidcraft-desktop-rectangle.json",
    ] {
        let text = std::fs::read_to_string(path).unwrap();
        let model = solidcraft_trivariate::json::parse(&text).unwrap();
        println!(
            "AUDIT {path}: {:?}",
            audit_operand(&model)
                .map(|b| b.parents.len())
                .map_err(|e| format!("{:?}: {}", e.code, e.details.explanation))
        );
    }
}

/// Regression (P3): at the acute outline vertices of corpus case gen20 the
/// fold was bounded by the first planner junction on the outline (rails of
/// 35/1536 mm at 4c37dd3). With the corner supports reserved by the planner
/// (and the fold prolongation as a fallback), both outer rails are now at
/// least 1/8 mm.
#[test]
fn acute_outline_vertices_keep_nontrivial_prepared_rails() {
    let spec = corpus::spec(20, SEED);
    let source = interchange::build(&corpus::recipe(&spec)).unwrap();
    let (prepared, _) = prepare_operand(&source, &PreparationPolicy::default()).unwrap();
    let baseline = body(&prepared);
    let minimum_rail_length_squared = Q::new(1.into(), 64.into());
    let mut checked = 0;
    for edge in &baseline.embedded_edges {
        let names = edge.adjacent_design_faces.join(" ");
        let acute = (names.contains("outline-1") && names.contains("outline-2"))
            || (names.contains("outline-4") && names.contains("outline-5"));
        if !acute {
            continue;
        }
        let parent = baseline.parent(&edge.segments[0].parent_id).unwrap();
        let [_, n1, n2] = parent.shape;
        let at = |u: usize| {
            let h = parent.controls[(u * n1 + 1) * n2];
            [
                Q::new(h[0].into(), h[3].into()),
                Q::new(h[1].into(), h[3].into()),
            ]
        };
        let corner = at(1);
        for end in [at(0), at(2)] {
            let (dx, dy) = (&end[0] - &corner[0], &end[1] - &corner[1]);
            assert!(
                &dx * &dx + &dy * &dy >= minimum_rail_length_squared,
                "{names}: rail shorter than 1/8 mm"
            );
        }
        checked += 1;
    }
    assert_eq!(checked, 2);
}

/// Regression (P3 planner decision): the acute outline vertices of gen20
/// accept usual treatment sizes through the public entry: fillet r = s and
/// chamfers (s, s), (s, 2s), (2s, s) for s = 1/2, 1 and 2 mm; replacing a
/// 2 mm chamfer by a 2 mm fillet equals the direct fillet, and the result
/// replays exactly.
#[test]
fn acute_vertices_accept_usual_sizes_through_the_public_entry() {
    let spec = corpus::spec(20, SEED);
    let source = interchange::build(&corpus::recipe(&spec)).unwrap();
    let (prepared, _) = prepare_operand(&source, &PreparationPolicy::default()).unwrap();
    let mm = |n: i64| Q::from_integer(n.into());
    let fillet = EdgeOperation::Fillet {
        radius_mm: measure(&mm(2)),
    };
    let chamfer = |a: i64, b: i64| EdgeOperation::Chamfer {
        setback_first_mm: measure(&mm(a)),
        setback_second_mm: measure(&mm(b)),
    };
    let acute: Vec<Edge> = edges(&source)
        .into_iter()
        .filter(|e| {
            let names = e.pair.join(" ");
            (names.contains("outline-1") && names.contains("outline-2"))
                || (names.contains("outline-4") && names.contains("outline-5"))
        })
        .collect();
    assert_eq!(acute.len(), 2);
    // The four operations of the sweep at usual sizes s = 1/2, 1 and 2 mm,
    // on both vertices (the 1 mm fillet was refused before the supports).
    for edge in &acute {
        for (n, d) in [(1i64, 2i64), (1, 1), (2, 1)] {
            let size = Q::new(n.into(), d.into());
            for (name, operation) in operations(&size) {
                let model = apply(&prepared, edge, operation)
                    .unwrap_or_else(|code| panic!("{:?} {name} at {size}: {code}", edge.pair));
                assert_eq!(ids(&body(&model)), ids(&body(&prepared)));
            }
        }
    }
    let edge = &acute[0];
    let first = apply(&prepared, edge, chamfer(2, 2)).unwrap();
    let replaced = apply(&first, edge, fillet).unwrap();
    let direct = apply(&prepared, edge, fillet).unwrap();
    assert_eq!(body(&replaced).parents, body(&direct).parents);
    assert_eq!(audit_operand(&replaced).unwrap(), body(&replaced));
}
