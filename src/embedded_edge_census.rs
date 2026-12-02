//! Exact cell valence of sharp semantic edges on audited whole-face complexes.
//! This is an inventory, not an embedded-parent constructor or edit admission.
use crate::{
    boundary_shell::{BoundaryShell, ShellFace},
    bracket::BracketBlock,
    edge_ops::request::classify_model,
    exact::{polynomial as p, projective::canonical_curve},
    incidence::{BlockSide, Incidence},
    json::{object, Json},
};
use num_rational::BigRational as Q;
use num_traits::{One, Zero};
use std::collections::{BTreeMap, BTreeSet};

type Result<T> = std::result::Result<T, String>;
type CurveKey = Vec<[i128; 4]>;

#[derive(Clone, Debug)]
struct CellEdge {
    block: String,
    axis: usize,
    fixed: [BlockSide; 2],
}

fn s(value: impl Into<String>) -> Json {
    Json::String(value.into())
}
fn n(value: usize) -> Json {
    Json::Number(value.to_string())
}
fn histogram(values: impl IntoIterator<Item = String>) -> Json {
    let mut counts = BTreeMap::<String, usize>::new();
    for value in values {
        *counts.entry(value).or_default() += 1;
    }
    Json::Object(
        counts
            .into_iter()
            .map(|(key, value)| (key, n(value)))
            .collect(),
    )
}

fn curve_key(controls: &[[i128; 4]], target: usize) -> Result<CurveKey> {
    let forward = canonical_curve(controls, target)?;
    let reverse = forward.iter().rev().copied().collect();
    Ok(forward.min(reverse))
}

fn cell_edges(blocks: &[BracketBlock], target: usize) -> Result<BTreeMap<CurveKey, Vec<CellEdge>>> {
    let mut all = BTreeMap::<CurveKey, Vec<CellEdge>>::new();
    for block in blocks {
        for axis in 0..3 {
            let fixed: Vec<_> = (0..3).filter(|other| *other != axis).collect();
            for first in [false, true] {
                for second in [false, true] {
                    let sides = [first, second];
                    let controls = (0..=block.degrees[axis])
                        .map(|at| {
                            let mut index = [0; 3];
                            index[axis] = at;
                            for k in 0..2 {
                                index[fixed[k]] = usize::from(sides[k]) * block.degrees[fixed[k]];
                            }
                            block.controls[(index[0] * (block.degrees[1] + 1) + index[1])
                                * (block.degrees[2] + 1)
                                + index[2]]
                                .map(i128::from)
                        })
                        .collect::<Vec<_>>();
                    let key = curve_key(&controls, target)?;
                    all.entry(key).or_default().push(CellEdge {
                        block: block.id.clone(),
                        axis,
                        fixed: std::array::from_fn(|k| BlockSide {
                            block: block.id.clone(),
                            axis: fixed[k],
                            upper: sides[k],
                        }),
                    });
                }
            }
        }
    }
    Ok(all)
}

fn adjacent_links(owners: &[CellEdge], incidence: &Incidence) -> Vec<(String, String)> {
    let mut links = Vec::new();
    for interface in &incidence.interfaces {
        if owners.iter().any(|e| e.fixed.contains(&interface.first))
            && owners.iter().any(|e| e.fixed.contains(&interface.second))
        {
            links.push((
                interface.first.block.clone(),
                interface.second.block.clone(),
            ));
        }
    }
    links
}

fn validate_fan(owners: &[CellEdge], links: &[(String, String)]) -> Result<()> {
    let mut neighbors = owners
        .iter()
        .map(|e| (e.block.clone(), Vec::<String>::new()))
        .collect::<BTreeMap<_, _>>();
    for (a, b) in links {
        neighbors
            .get_mut(a)
            .ok_or("fan interface has no first owner")?
            .push(b.clone());
        neighbors
            .get_mut(b)
            .ok_or("fan interface has no second owner")?
            .push(a.clone());
    }
    let mut seen = BTreeSet::new();
    let mut pending = vec![owners.first().ok_or("empty material fan")?.block.clone()];
    while let Some(cell) = pending.pop() {
        if seen.insert(cell.clone()) {
            pending.extend(neighbors[&cell].clone());
        }
    }
    if links.len() + 1 != owners.len()
        || seen.len() != owners.len()
        || neighbors.values().any(|v| v.len() > 2)
    {
        return Err("incident cells do not form an open face fan".into());
    }
    Ok(())
}

fn corner_pattern(edges: &[CellEdge]) -> &'static str {
    match edges.len() {
        0 => "none",
        1 => "one",
        3 => "three",
        4 => "four",
        2 if edges[0].axis != edges[1].axis => "different_parameter_axes",
        2 => {
            let differences = edges[0]
                .fixed
                .iter()
                .zip(&edges[1].fixed)
                .filter(|(a, b)| a.axis == b.axis && a.upper != b.upper)
                .count();
            if differences == 2 {
                "two_opposite"
            } else {
                "two_adjacent"
            }
        }
        _ => "unsupported_incidence",
    }
}

fn components(controls: &[[i64; 4]]) -> [p::Polynomial; 4] {
    std::array::from_fn(|axis| {
        p::bernstein_to_power(
            &controls
                .iter()
                .map(|point| Q::from_integer(point[axis].into()))
                .collect::<Vec<_>>(),
        )
    })
}

fn signed_turn(shell: &BoundaryShell, edge: usize, uses: &[usize]) -> Result<p::Polynomial> {
    let [a, b] = uses else {
        return Err("design edge needs two shell cofaces".into());
    };
    let row = |face: &ShellFace| -> Result<_> {
        let at = face
            .loop_edges
            .iter()
            .position(|(e, _)| *e == edge)
            .ok_or("missing shell coedge")?;
        let forward = face.loop_edges[at].1;
        Ok((
            crate::edge_treatment_plan::adjacent(face, face.loop_sides[at], forward),
            forward,
        ))
    };
    let (a, forward) = row(&shell.faces[*a])?;
    let (b, _) = row(&shell.faces[*b])?;
    let e = components(&shell.edges[edge].controls);
    let a = components(&a);
    let b = components(&b);
    // Positive denominators do not affect the sign. T is oriented along the
    // first exterior coface; A and B point into the two physical faces.
    let t: [p::Polynomial; 3] = std::array::from_fn(|i| {
        p::sub(
            &p::mul(&p::derivative(&e[i]), &e[3]),
            &p::mul(&e[i], &p::derivative(&e[3])),
        )
    });
    let a: [p::Polynomial; 3] =
        std::array::from_fn(|i| p::sub(&p::mul(&a[i], &e[3]), &p::mul(&e[i], &a[3])));
    let b: [p::Polynomial; 3] =
        std::array::from_fn(|i| p::sub(&p::mul(&b[i], &e[3]), &p::mul(&e[i], &b[3])));
    let mut determinant = vec![Q::zero()];
    for i in 0..3 {
        let j = (i + 1) % 3;
        let k = (i + 2) % 3;
        determinant = p::add(
            &determinant,
            &p::mul(&t[i], &p::sub(&p::mul(&a[j], &b[k]), &p::mul(&a[k], &b[j]))),
        );
    }
    Ok(if forward {
        determinant
    } else {
        p::scale(&determinant, &-Q::one())
    })
}

fn sign_bound(polynomial: &p::Polynomial, interval: [Q; 2], depth: usize) -> Result<i8> {
    let (lo, hi) = p::polynomial_bernstein_range(
        polynomial,
        p::degree(polynomial),
        &interval[0],
        &interval[1],
    )?;
    if lo >= Q::zero() && hi > Q::zero() {
        return Ok(1);
    }
    if hi <= Q::zero() && lo < Q::zero() {
        return Ok(-1);
    }
    if depth == 0 || p::is_zero(polynomial) {
        return Ok(0);
    }
    let middle = (&interval[0] + &interval[1]) / Q::from_integer(2.into());
    let a = sign_bound(polynomial, [interval[0].clone(), middle.clone()], depth - 1)?;
    let b = sign_bound(polynomial, [middle, interval[1].clone()], depth - 1)?;
    Ok(if a == b { a } else { 0 })
}

fn turn(shell: &BoundaryShell, edge: usize, uses: &[usize]) -> Result<&'static str> {
    Ok(
        match sign_bound(&signed_turn(shell, edge, uses)?, [Q::zero(), Q::one()], 8)? {
            -1 => "convex",
            1 => "reentrant",
            _ => "unresolved",
        },
    )
}

fn role_pair(pair: &[String; 2]) -> Result<[String; 2]> {
    let role = |name: &str| -> Result<String> {
        Ok(crate::json::parse(name)?
            .items()?
            .get(1)
            .ok_or("missing lineage role")?
            .text()?
            .to_owned())
    };
    Ok([role(&pair[0])?, role(&pair[1])?])
}

struct Segment {
    edge: usize,
    controls: CurveKey,
    owners: Vec<CellEdge>,
    links: Vec<(String, String)>,
    shape: &'static str,
    dihedral: &'static str,
}

struct Inputs<'a> {
    shell: &'a BoundaryShell,
    inventory: &'a BTreeMap<CurveKey, Vec<CellEdge>>,
    incidence: &'a Incidence,
    uses: Vec<Vec<usize>>,
    target: usize,
}

impl Inputs<'_> {
    fn segment(&self, edge: usize) -> Result<Segment> {
        let controls = self.shell.edges[edge]
            .controls
            .iter()
            .map(|h| h.map(i128::from))
            .collect::<Vec<_>>();
        let owners = self
            .inventory
            .get(&curve_key(&controls, self.target)?)
            .ok_or("shell edge has no exact cell-edge trace")?
            .clone();
        let ids = owners.iter().map(|e| &e.block).collect::<BTreeSet<_>>();
        if ids.len() != owners.len() {
            return Err("one cell has coincident tensor edges at a design edge".into());
        }
        let links = adjacent_links(&owners, self.incidence);
        validate_fan(&owners, &links)?;
        let shape = if crate::exact::homogeneous_controls_span_surface(&controls) {
            "curved"
        } else {
            "straight"
        };
        Ok(Segment {
            edge,
            controls,
            owners,
            links,
            shape,
            dihedral: turn(self.shell, edge, &self.uses[edge])?,
        })
    }
}

fn owner_record(owner: &CellEdge) -> Json {
    object([
        ("block", s(owner.block.clone())),
        ("edge_parameter_axis", n(owner.axis)),
        (
            "fixed_sides",
            Json::Array(
                owner
                    .fixed
                    .iter()
                    .map(|f| object([("axis", n(f.axis)), ("upper", Json::Bool(f.upper))]))
                    .collect(),
            ),
        ),
    ])
}

fn segment_record(segment: &Segment) -> Json {
    let ends = [segment.controls[0], *segment.controls.last().unwrap()];
    object([
        ("shell_edge", n(segment.edge)),
        ("q", n(segment.owners.len())),
        ("curve", s(segment.shape)),
        ("dihedral", s(segment.dihedral)),
        (
            "endpoints_homogeneous",
            Json::Array(
                ends.into_iter()
                    .map(|point| {
                        Json::Array(
                            point
                                .into_iter()
                                .map(|v| Json::Number(v.to_string()))
                                .collect(),
                        )
                    })
                    .collect(),
            ),
        ),
        (
            "incident_cells",
            Json::Array(segment.owners.iter().map(owner_record).collect()),
        ),
        (
            "fan_interfaces",
            Json::Array(
                segment
                    .links
                    .iter()
                    .map(|(a, b)| Json::Array(vec![s(a.clone()), s(b.clone())]))
                    .collect(),
            ),
        ),
        ("fold_pair_topology", Json::Bool(segment.owners.len() == 2)),
    ])
}

#[derive(Default)]
struct Summary {
    chains: Vec<Json>,
    by_class: Vec<String>,
    all_q: Vec<String>,
    vertical_corners: BTreeMap<String, Vec<CellEdge>>,
}

impl Summary {
    fn add_chain(
        &mut self,
        chain: crate::edge_ops::request::ClassifiedChain,
        inputs: &Inputs,
    ) -> Result<()> {
        let class = format!("{:?}", chain.class);
        let roles = role_pair(&chain.adjacent_design_faces)?;
        let mut segments = Vec::new();
        let mut chain_q = Vec::new();
        for edge in chain.partition_edges {
            let segment = inputs.segment(edge)?;
            if class == "V" {
                for owner in &segment.owners {
                    self.vertical_corners
                        .entry(owner.block.clone())
                        .or_default()
                        .push(owner.clone());
                }
            }
            let q = segment.owners.len();
            self.all_q.push(q.to_string());
            chain_q.push(q.to_string());
            self.by_class.push(format!(
                "{class}/{}/{}/{}/{}/q{q}",
                roles[0], roles[1], segment.shape, segment.dihedral
            ));
            segments.push(segment_record(&segment));
        }
        self.chains.push(object([
            (
                "design_faces",
                Json::Array(chain.adjacent_design_faces.into_iter().map(s).collect()),
            ),
            ("class", s(class)),
            ("piece_index", n(chain.piece_index)),
            ("roles", Json::Array(roles.into_iter().map(s).collect())),
            ("q_by_segment", histogram(chain_q)),
            ("segments", Json::Array(segments)),
        ]));
        Ok(())
    }

    fn report(self, blocks: &[BracketBlock]) -> Json {
        let mut patterns = Vec::new();
        let cells = blocks
            .iter()
            .map(|block| {
                let edges = self
                    .vertical_corners
                    .get(&block.id)
                    .map(Vec::as_slice)
                    .unwrap_or_default();
                let pattern = corner_pattern(edges);
                patterns.push(pattern.to_owned());
                object([
                    ("block", s(block.id.clone())),
                    ("vertical_sharp_corner_count", n(edges.len())),
                    ("vertical_corner_pattern", s(pattern)),
                ])
            })
            .collect();
        object([
            ("status", s("inventoried")),
            ("cell_count", n(blocks.len())),
            ("design_chain_count", n(self.chains.len())),
            ("segment_count", n(self.all_q.len())),
            ("q_by_segment", histogram(self.all_q)),
            ("class_role_shape_turn_q", histogram(self.by_class)),
            ("vertical_corner_patterns", histogram(patterns)),
            ("cells", Json::Array(cells)),
            ("chains", Json::Array(self.chains)),
        ])
    }
}

/// Count distinct incident cells for each sharp design-edge segment. The
/// returned diagnostic JSON is not a new native model or persistence format.
pub fn census(model: &Json) -> Result<Json> {
    let chains =
        classify_model(model).map_err(|e| format!("{:?}: {}", e.code, e.details.explanation))?;
    let report = object([("status", s("valid")), ("cavities", n(0))]);
    let shell =
        crate::boundary_shell::shell_from_faces_unclassified(model, &report, "edge_census")?;
    let blocks = crate::bracket_json::decode_blocks(model)?;
    let target = blocks
        .iter()
        .flat_map(|b| b.degrees)
        .max()
        .ok_or("empty body")?;
    let inventory = cell_edges(&blocks, target)?;
    let incidence = crate::incidence::enumerate_faces(&blocks)?;
    let mut uses = vec![Vec::new(); shell.edges.len()];
    for (face, f) in shell.faces.iter().enumerate() {
        for (edge, _) in &f.loop_edges {
            uses[*edge].push(face);
        }
    }
    let inputs = Inputs {
        shell: &shell,
        inventory: &inventory,
        incidence: &incidence,
        uses,
        target,
    };
    let mut summary = Summary::default();
    for chain in chains {
        summary.add_chain(chain, &inputs)?;
    }
    Ok(summary.report(&blocks))
}
