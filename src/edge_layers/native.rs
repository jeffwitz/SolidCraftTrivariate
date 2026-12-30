//! Exact incidence only. No spatial welding or nearest-edge selection.
use super::*;
use crate::{
    exact::{bezier::Q, frame::Point3, spline_tensor, vector::Coefficient},
    nurbs_body::{layer_cells, transport, TensorBody},
    nurbs_volume::{rational, BezierCellView},
};
use std::array::from_fn;

type Spans = [BezierCellView<Q>];

/// Vertex IDs are local to this view. Region indices refer to the unchanged
/// body's boundary_regions, including disjoint pieces of the same host face.
#[derive(Clone)]
pub struct SharpView {
    pub cells: Vec<Cell>,
    pub points: Vec<Point3>,
    pub regions: Map<Face, usize>,
    pub turns: Map<Edge, Turn>,
}

pub(super) fn tangents(a: usize) -> [usize; 2] {
    [[1, 2], [0, 2], [0, 1]][a]
}

impl SharpView {
    /// Requires a valid positively oriented sharp input. Structural checks
    /// establish adjacency and traces, not global injectivity of the operand.
    pub fn from_body<C: Coefficient>(
        body: &TensorBody<C>,
        budget: usize,
    ) -> std::result::Result<Self, String> {
        match layer_cells(body, budget) {
            Ok(spans) => Self::from_spans(body, &spans),
            Err(original) => placement::local_view(body, budget, &original),
        }
    }

    pub(super) fn from_spans<C: Coefficient>(
        body: &TensorBody<C>,
        spans: &Spans,
    ) -> std::result::Result<Self, String> {
        let (geometry, m) = FaceIncidence::collect(body, spans)?;
        let mut turns = Map::new();
        for (&e, pair) in &m.boundary {
            let [a, b] = [0, 1].map(|i| {
                let f = pair[i];
                let c = m.owners[&f][0];
                (
                    &spans[c].block,
                    m.cycle[&f].map(|v| geometry.cells[c].iter().position(|&w| w == v).unwrap()),
                )
            });
            let cycle = m.cycle[&pair[0]];
            let i = rim(cycle).iter().position(|&x| x == e).unwrap();
            let j = rim(m.cycle[&pair[1]]).iter().position(|&x| x == e).unwrap();
            if cycle[i] != m.cycle[&pair[1]][(j + 1) % 4] {
                return Err("inconsistent boundary orientation".into());
            }
            turns.insert(e, super::turn::classify(a, i, b, j)?);
        }
        Ok(Self {
            cells: geometry.cells,
            turns,
            regions: geometry.regions,
            points: geometry.points,
        })
    }
    pub fn plan(&self, edges: &[Edge]) -> Result<Plan> {
        plan(&self.cells, &self.turns, edges)
    }
}

/// A whole-face view checks trace orientation and ownership without
/// inferring dihedral angles. It cannot authorize a finishing operation.
pub struct FaceIncidence {
    pub cells: Vec<Cell>,
    pub points: Vec<Point3>,
    pub regions: Map<Face, usize>,
}

impl FaceIncidence {
    pub fn from_body<C: Coefficient>(
        body: &TensorBody<C>,
        budget: usize,
    ) -> std::result::Result<Self, String> {
        match layer_cells(body, budget) {
            Ok(spans) => Self::collect(body, &spans).map(|(geometry, _)| geometry),
            Err(original) => {
                let SharpView {
                    cells,
                    points,
                    regions,
                    ..
                } = placement::local_view(body, budget, &original)?;
                Ok(Self {
                    cells,
                    points,
                    regions,
                })
            }
        }
    }

    fn collect<C: Coefficient>(
        body: &TensorBody<C>,
        spans: &Spans,
    ) -> std::result::Result<(Self, Complex), String> {
        let mut ids = Map::new();
        let mut points = vec![];
        let mut cells = Vec::new();
        for s in spans {
            let d = s.block.degrees;
            let mut cell = [0; 8];
            for (p, id) in cell.iter_mut().enumerate() {
                let at = from_fn(|a| d[a] * ((p >> a) & 1));
                let uvw = from_fn(|a| rational(s.domain[a][(p >> a) & 1]));
                let h = &s.block.controls[spline_tensor::index(d.map(|n| n + 1), at)];
                let point = from_fn(|i| &h[i] / &h[3]);
                *id = *ids.entry((s.parent_id.as_str(), uvw)).or_insert_with(|| {
                    points.push(point.clone());
                    points.len() - 1
                });
                if points[*id] != point {
                    return Err("discontinuous parent vertex".into());
                }
            }
            cells.push(cell);
        }
        let roots = identify(body, &ids, &points)?;
        let mut dense = Map::new();
        let mut vertices = vec![];
        for id in cells.iter_mut().flatten() {
            *id = *dense.entry(roots[*id]).or_insert_with(|| {
                vertices.push(points[*id].clone());
                vertices.len() - 1
            });
        }
        let m = Complex::build(&cells)?;
        let regions = owners(body, spans, &cells, &m)?;
        Ok((
            Self {
                cells,
                regions,
                points: vertices,
            },
            m,
        ))
    }
}

pub(super) fn identify<C: Coefficient>(
    body: &TensorBody<C>,
    ids: &Map<(&str, Point3), usize>,
    points: &[Point3],
) -> Result<Vec<usize>> {
    let mut adjacency = vec![vec![]; points.len()];
    let ends: Map<_, _> = body
        .parents
        .iter()
        .map(|p| {
            let domain = p.domain().map_err(|_| "invalid sharp domain")?;
            Ok((p.id.as_str(), domain.map(|i| i.map(rational))))
        })
        .collect::<Result<_>>()?;
    let mut links = Map::<&str, Vec<_>>::new();
    for link in &body.interfaces {
        links.entry(&link.first.parent_id).or_default().push(link);
    }
    for ((id, x), &v) in ids {
        for link in links.get(id).into_iter().flatten() {
            let (a, b) = (&link.first, &link.second);
            if x[a.axis] != ends[*id][a.axis][a.upper as usize] {
                continue;
            }
            let [u, w] = tangents(a.axis);
            let Some((i, p)) = transport(link, true, 0, &x[u]) else {
                continue;
            };
            let Some((j, q)) = transport(link, true, 1, &x[w]) else {
                continue;
            };
            let target = b.parent_id.as_str();
            let mut y = ends[target].clone().map(|r| r[b.upper as usize].clone());
            let axes = tangents(b.axis);
            y[axes[i]] = p;
            y[axes[j]] = q;
            let &z = ids.get(&(target, y)).ok_or("missing interface image")?;
            if points[v] != points[z] {
                return Err("unequal interface vertices");
            }
            adjacency[v].push(z);
            adjacency[z].push(v);
        }
    }
    let mut root = vec![usize::MAX; points.len()];
    for seed in 0..root.len() {
        if root[seed] != usize::MAX {
            continue;
        }
        let mut todo = vec![seed];
        while let Some(v) = todo.pop() {
            if root[v] == usize::MAX {
                root[v] = seed;
                todo.extend(&adjacency[v]);
            }
        }
    }
    Ok(root)
}

fn owners<C: Coefficient>(
    body: &TensorBody<C>,
    spans: &Spans,
    cells: &[Cell],
    m: &Complex,
) -> Result<Map<Face, usize>> {
    let mut regions = Map::new();
    for (c, cell) in cells.iter().enumerate() {
        let span = &spans[c];
        for (i, q) in cycles(cell).into_iter().enumerate() {
            let f = key(q);
            if m.owners[&f].len() != 1 {
                continue;
            }
            let mut found = body.boundary_regions.iter().enumerate().filter(|(_, r)| {
                let b = &r.region;
                b.parent_id == span.parent_id
                    && b.axis == i / 2
                    && b.upper == (i % 2 == 1)
                    && tangents(b.axis).into_iter().enumerate().all(|(k, a)| {
                        let [lo, hi] = span.domain[a].map(rational);
                        let [l, h] = b.domain[k].map(rational);
                        l <= lo && hi <= h
                    })
            });
            let (index, _) = found.next().ok_or("missing sharp exterior region")?;
            if found.next().is_some() {
                return Err("ambiguous sharp exterior region");
            }
            regions.insert(f, index);
        }
    }
    Ok(regions)
}
