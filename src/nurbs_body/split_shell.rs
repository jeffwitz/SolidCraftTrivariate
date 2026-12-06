//! Boundary shell of a native body without conforming refinement.
//!
//! Every design region contributes one face per Bézier cell of its own
//! parent; neighbours are not refined. Where the corner of a neighbouring
//! face lies inside a cell side (a T junction between parents parameterized
//! differently), that side is split there into several exact edges, so the
//! face loop has more than four edges on a tensor surface. A T junction is
//! admitted on a straight side with linear parameter only (the cuts and
//! layer seams of planner sections); elsewhere it is refused.

use super::NurbsBody;
use crate::boundary_shell::{
    canonical_edge, extract, intern_vertex, reachable, BoundaryShell, ShellEdge, ShellFace,
};
use crate::exact::bezier::{split, Q};
use num_traits::{One, ToPrimitive, Zero};
use std::collections::{BTreeMap, BTreeSet};

type Result<T> = std::result::Result<T, &'static str>;

fn affine(h: &[i128; 4]) -> [Q; 3] {
    std::array::from_fn(|k| Q::new(h[k].into(), h[3].into()))
}

fn to_q(points: &[[i64; 4]]) -> Vec<[Q; 4]> {
    points
        .iter()
        .map(|p| p.map(|v| Q::from_integer(v.into())))
        .collect()
}

/// Primitive integer homogeneous controls of an exact curve.
fn to_integers(points: &[[Q; 4]]) -> Result<Vec<[i64; 4]>> {
    use num_integer::Integer;
    let scale = points
        .iter()
        .flatten()
        .fold(num_bigint::BigInt::one(), |l, q| l.lcm(q.denom()));
    let ints: Vec<[num_bigint::BigInt; 4]> = points
        .iter()
        .map(|p| {
            p.clone()
                .map(|q| (q * Q::from_integer(scale.clone())).to_integer())
        })
        .collect();
    let divisor = ints
        .iter()
        .flatten()
        .fold(num_bigint::BigInt::zero(), |g, v| g.gcd(v));
    if divisor.is_zero() {
        return Err("zero edge net");
    }
    ints.iter()
        .map(|p| {
            let mut out = [0i64; 4];
            for k in 0..4 {
                out[k] = (&p[k] / &divisor)
                    .to_i64()
                    .ok_or("split edge storage overflow")?;
            }
            Ok(out)
        })
        .collect()
}

/// Parameter of `point` on a straight curve with linear parameter, if it is
/// strictly inside; `None` when the curve is not straight-linear or the point
/// is not on it.
fn linear_parameter(curve: &[[i64; 4]], point: &[Q; 3]) -> Option<Q> {
    let q: Vec<[Q; 4]> = to_q(curve);
    if q.iter().any(|p| p[3] != q[0][3]) {
        return None;
    }
    let a: Vec<[Q; 3]> = q
        .iter()
        .map(|p| std::array::from_fn(|k| &p[k] / &p[3]))
        .collect();
    let n = a.len() - 1;
    let d: [Q; 3] = std::array::from_fn(|k| &a[n][k] - &a[0][k]);
    // Equally spaced collinear controls: linear parameter.
    for (i, p) in a.iter().enumerate() {
        let t = Q::new(i.into(), n.max(1).into());
        if (0..3).any(|k| p[k] != &a[0][k] + &t * &d[k]) {
            return None;
        }
    }
    let length2: Q = (0..3).map(|k| &d[k] * &d[k]).sum();
    if length2.is_zero() {
        return None;
    }
    let t = (0..3).map(|k| (&point[k] - &a[0][k]) * &d[k]).sum::<Q>() / length2;
    let on = (0..3).all(|k| point[k] == &a[0][k] + &t * &d[k]);
    (on && t > Q::zero() && t < Q::one()).then_some(t)
}

/// Split a curve at increasing interior parameters.
fn pieces(curve: &[[i64; 4]], cuts: &[Q]) -> Result<Vec<Vec<[i64; 4]>>> {
    let mut out = Vec::new();
    let mut rest = to_q(curve);
    let mut start = Q::zero();
    for t in cuts {
        let local = (t - &start) / (Q::one() - &start);
        let (left, right) = split(&rest, &local);
        out.push(to_integers(&left)?);
        rest = right;
        start = t.clone();
    }
    out.push(to_integers(&rest)?);
    Ok(out)
}

struct RawFace {
    /// Index of the design boundary region in `NurbsBody::boundary_regions`.
    region: usize,
    feature: String,
    block: String,
    side: String,
    degrees: [usize; 2],
    controls: Vec<[i64; 4]>,
    ring: Vec<Vec<[i64; 4]>>,
    same_sense: bool,
}

impl NurbsBody {
    /// Closed boundary shell of the design regions, one face per Bézier
    /// cell of each region's parent, T junctions split on straight sides.
    pub(crate) fn split_edge_shell(&self) -> Result<BoundaryShell> {
        sew(self.split_raw_faces()?)
    }

    /// Design boundary region (index in `boundary_regions`) of every face of
    /// the split-edge shell, in STEP face order: the host's face ordinals of
    /// an ungrouped import of `export_step_split_edges`.
    pub fn split_edge_face_regions(&self) -> Result<Vec<usize>> {
        Ok(self.split_raw_faces()?.iter().map(|f| f.region).collect())
    }

    fn split_raw_faces(&self) -> Result<Vec<RawFace>> {
        let mut raw = Vec::new();
        for parent in &self.parents {
            let cells = parent
                .extract_bezier()
                .map_err(|_| "parent Bezier extraction")?;
            for (index, region) in self
                .boundary_regions
                .iter()
                .enumerate()
                .filter(|(_, r)| r.region.parent_id == parent.id)
            {
                let r = &region.region;
                let tangents: [usize; 2] = match r.axis {
                    0 => [1, 2],
                    1 => [0, 2],
                    _ => [0, 1],
                };
                let domain = parent.domain().map_err(|_| "parent domain")?;
                let end = domain[r.axis][usize::from(r.upper)];
                for (c, cell) in cells.iter().enumerate() {
                    let value = crate::nurbs_volume::rational;
                    let inside = tangents.iter().enumerate().all(|(k, &axis)| {
                        value(r.domain[k][0]) <= value(cell.domain[axis][0])
                            && value(cell.domain[axis][1]) <= value(r.domain[k][1])
                    });
                    if cell.domain[r.axis][usize::from(r.upper)] != end || !inside {
                        continue;
                    }
                    let (degrees, controls) = extract(&cell.block, r.axis, r.upper);
                    let [p, q] = degrees;
                    let at = |i: usize, j: usize| controls[i * (q + 1) + j];
                    let mut ring: Vec<Vec<[i64; 4]>> = vec![
                        (0..=p).map(|i| at(i, 0)).collect(),
                        (0..=q).map(|j| at(p, j)).collect(),
                        (0..=p).rev().map(|i| at(i, q)).collect(),
                        (0..=q).rev().map(|j| at(0, j)).collect(),
                    ];
                    let same_sense = r.upper ^ (r.axis == 1);
                    if !same_sense {
                        ring.reverse();
                        for curve in &mut ring {
                            curve.reverse();
                        }
                    }
                    raw.push(RawFace {
                        region: index,
                        feature: region.feature.clone(),
                        block: format!("{}#{c}", parent.id),
                        side: format!("{}{}", ["u", "v", "w"][r.axis], u8::from(r.upper)),
                        degrees,
                        controls,
                        ring,
                        same_sense,
                    });
                }
            }
        }
        Ok(raw)
    }
}

fn sew(raw: Vec<RawFace>) -> Result<BoundaryShell> {
    let mut vertices = Vec::new();
    let mut vertex_index = BTreeMap::new();
    for face in &raw {
        for curve in &face.ring {
            intern_vertex(curve[0], &mut vertices, &mut vertex_index)?;
            intern_vertex(*curve.last().unwrap(), &mut vertices, &mut vertex_index)?;
        }
    }
    let points: Vec<[Q; 3]> = vertices.iter().map(affine).collect();
    let mut edges: Vec<ShellEdge> = Vec::new();
    let mut by_ends: BTreeMap<[usize; 2], Vec<usize>> = BTreeMap::new();
    let mut uses: Vec<Vec<(usize, bool)>> = Vec::new();
    let mut faces = Vec::new();
    for face in raw {
        let mut loop_edges = Vec::new();
        let mut loop_sides = Vec::new();
        for (slot, curve) in face.ring.iter().enumerate() {
            let a = intern_vertex(curve[0], &mut vertices, &mut vertex_index)?;
            let b = intern_vertex(*curve.last().unwrap(), &mut vertices, &mut vertex_index)?;
            if a == b {
                continue; // collapsed side
            }
            let mut interior: Vec<(Q, usize)> = (0..points.len())
                .filter(|&v| v != a && v != b)
                .filter_map(|v| linear_parameter(curve, &points[v]).map(|t| (t, v)))
                .collect();
            interior.sort();
            let cuts: Vec<Q> = interior.iter().map(|(t, _)| t.clone()).collect();
            let chain: Vec<usize> = std::iter::once(a)
                .chain(interior.iter().map(|(_, v)| *v))
                .chain(std::iter::once(b))
                .collect();
            for (k, piece) in pieces(curve, &cuts)?.into_iter().enumerate() {
                let ends = [chain[k], chain[k + 1]];
                let key = [ends[0].min(ends[1]), ends[0].max(ends[1])];
                let candidates = by_ends.entry(key).or_default();
                let mut found = None;
                for &e in candidates.iter() {
                    let size = piece.len().max(edges[e].controls.len());
                    let forward = edges[e].vertices == ends;
                    let mut mine = canonical_edge(&piece, size)?;
                    if !forward {
                        mine.reverse();
                    }
                    let theirs = canonical_edge(&edges[e].controls, size)?;
                    let same = mine == theirs
                        || crate::exact::projective::canonical_curve(&mine, size - 1)?
                            == crate::exact::projective::canonical_curve(&theirs, size - 1)?;
                    if same {
                        found = Some((e, forward));
                        break;
                    }
                }
                let (e, forward) = match found {
                    Some(hit) => hit,
                    None => {
                        edges.push(ShellEdge {
                            vertices: ends,
                            controls: piece,
                        });
                        uses.push(Vec::new());
                        candidates.push(edges.len() - 1);
                        (edges.len() - 1, true)
                    }
                };
                uses[e].push((faces.len(), forward));
                loop_edges.push((e, forward));
                loop_sides.push(slot);
            }
        }
        if loop_edges.len() < 3 {
            return Err("degenerate split boundary face");
        }
        faces.push(ShellFace {
            feature: face.feature,
            block: face.block,
            side: face.side,
            degrees: face.degrees,
            controls: face.controls,
            loop_edges,
            loop_sides,
            same_sense: face.same_sense,
        });
    }
    let mut adjacent = BTreeMap::<usize, Vec<usize>>::new();
    for entries in &uses {
        let [(a, first), (b, second)] = entries.as_slice() else {
            return Err("nonmanifold split boundary edge");
        };
        if a == b || first == second {
            return Err("inconsistent split boundary winding");
        }
        adjacent.entry(*a).or_default().push(*b);
        adjacent.entry(*b).or_default().push(*a);
    }
    let mut components = Vec::new();
    let mut pending: BTreeSet<usize> = (0..faces.len()).collect();
    while let Some(&seed) = pending.first() {
        let connected = reachable(seed, &adjacent);
        for i in &connected {
            pending.remove(i);
        }
        components.push(connected.into_iter().collect());
    }
    Ok(BoundaryShell {
        vertices,
        edges,
        faces,
        exterior_count: components.len(),
        components,
    })
}

#[cfg(test)]
mod orientation_tests {
    fn eval(degrees: [usize; 2], c: &[[i64; 4]], a: f64, b: f64) -> [f64; 3] {
        let [p, q] = degrees;
        let bern = |n: usize, i: usize, t: f64| {
            let mut c = 1.0;
            for k in 0..i {
                c = c * (n - k) as f64 / (k + 1) as f64;
            }
            c * t.powi(i as i32) * (1.0 - t).powi((n - i) as i32)
        };
        let mut h = [0.0; 4];
        for i in 0..=p {
            for j in 0..=q {
                let w = bern(p, i, a) * bern(q, j, b);
                for k in 0..4 {
                    h[k] += w * c[i * (q + 1) + j][k] as f64;
                }
            }
        }
        [h[0] / h[3], h[1] / h[3], h[2] / h[3]]
    }

    /// Every split face, oriented by `same_sense`, has its normal pointing
    /// out of the material (independent float point-membership oracle on an
    /// L-shaped extrusion).
    #[test]
    fn split_faces_point_out_of_the_material() {
        let recipe = crate::json::parse(r#"{"base_operation_id":"gen03-op","family":"sketch_layers_v2","height_mm":6,"operations":[],"outer":{"entity_ids":["a","b","c","d","e","f"],"id":"o","vertices":[[0,0],[40,0],[40,14],[14,14],[14,36],[0,36]]}}"#).unwrap();
        let body = crate::section_patches::native_body(&recipe).unwrap();
        let shell = body.split_edge_shell().unwrap();
        let inside = |p: [f64; 3]| {
            p[2] > 0.0
                && p[2] < 6.0
                && p[0] > 0.0
                && p[1] > 0.0
                && ((p[0] < 40.0 && p[1] < 14.0) || (p[0] < 14.0 && p[1] < 36.0))
        };
        for (i, f) in shell.faces.iter().enumerate() {
            let s = eval(f.degrees, &f.controls, 0.5, 0.5);
            let da = eval(f.degrees, &f.controls, 0.5001, 0.5);
            let db = eval(f.degrees, &f.controls, 0.5, 0.5001);
            let u = [da[0] - s[0], da[1] - s[1], da[2] - s[2]];
            let v = [db[0] - s[0], db[1] - s[1], db[2] - s[2]];
            let n = [
                u[1] * v[2] - u[2] * v[1],
                u[2] * v[0] - u[0] * v[2],
                u[0] * v[1] - u[1] * v[0],
            ];
            let l = (n[0] * n[0] + n[1] * n[1] + n[2] * n[2]).sqrt();
            let sign = if f.same_sense { 1.0 } else { -1.0 };
            let out = [
                s[0] + sign * n[0] / l * 1e-3,
                s[1] + sign * n[1] / l * 1e-3,
                s[2] + sign * n[2] / l * 1e-3,
            ];
            assert!(
                !inside(out),
                "face {i} {} {} {}",
                f.feature,
                f.block,
                f.side
            );
        }
    }
}

#[cfg(test)]
mod corner_diagnostic {
    #[test]
    #[ignore = "diagnostic"]
    fn print_flat_corners() {
        let path = std::env::var("PATCH_RECIPE").unwrap();
        let recipe = crate::json::parse(&std::fs::read_to_string(path).unwrap()).unwrap();
        let body = crate::section_patches::native_body(&recipe).unwrap();
        let shell = body.split_edge_shell().unwrap();
        let regions = body.split_edge_face_regions().unwrap();
        for (i, f) in shell.faces.iter().enumerate() {
            let [p, q] = f.degrees;
            let at = |a: usize, b: usize| {
                let h = f.controls[a * (q + 1) + b];
                [
                    h[0] as f64 / h[3] as f64,
                    h[1] as f64 / h[3] as f64,
                    h[2] as f64 / h[3] as f64,
                ]
            };
            let sub = |x: [f64; 3], y: [f64; 3]| [x[0] - y[0], x[1] - y[1], x[2] - y[2]];
            for (a, b, da, db) in [
                (0, 0, 1i64, 1i64),
                (p, 0, -1, 1),
                (0, q, 1, -1),
                (p, q, -1, -1),
            ] {
                let c = at(a, b);
                let u = sub(at((a as i64 + da) as usize, b), c);
                let v = sub(at(a, (b as i64 + db) as usize), c);
                let n = [
                    u[1] * v[2] - u[2] * v[1],
                    u[2] * v[0] - u[0] * v[2],
                    u[0] * v[1] - u[1] * v[0],
                ];
                let len = |x: [f64; 3]| (x[0] * x[0] + x[1] * x[1] + x[2] * x[2]).sqrt();
                let s = len(n) / (len(u) * len(v)).max(1e-300);
                if !(s > 1e-6) {
                    let r = &body.boundary_regions[regions[i]];
                    println!("face {i} {} {} {} corner ({a},{b}) deg {:?} sin {s:e} |u| {:e} |v| {:e} lineage {}", f.feature, f.block, f.side, f.degrees, len(u), len(v), r.lineage);
                }
            }
        }
    }
}
