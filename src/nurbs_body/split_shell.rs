//! Boundary shell of a native body without conforming refinement.
//!
//! Every design region contributes one face per parent: a single (multi
//! span) B-spline surface whose interior knots are not host edges; its
//! loop is made of the exact boundary pieces of its Bézier cells.
//! Neighbours are not refined. Where the corner of a neighbouring
//! face lies inside a cell side (a T junction between parents parameterized
//! differently), that side is split there into several exact edges, so the
//! face loop has more than four edges on a tensor surface. For an exactly
//! recognized monotone rational straight side, sewing uses its canonical
//! degree-one segment and splits it at every interned foreign vertex. Curved
//! sides use the common knot partition of their certified incident interfaces.

use super::straight_segment::canonical_straight_segment;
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
    /// Tensor side (0-3) of each ring curve.
    slots: Vec<usize>,
    same_sense: bool,
    knots: Option<[Vec<crate::constraint_system::Ratio>; 2]>,
}

/// Exact net and knots of the side `axis`/`upper` of `parent` restricted to
/// the knot-aligned rectangle `domain` of its two tangent parameters
/// (ascending axes): bounds raised to full multiplicity by exact knot
/// insertion, then sliced.
fn region_surface(
    parent: &crate::nurbs_volume::NurbsVolume,
    axis: usize,
    upper: bool,
    tangents: [usize; 2],
    domain: &[[crate::constraint_system::Ratio; 2]; 2],
) -> Result<(
    [usize; 2],
    Vec<[i64; 4]>,
    [Vec<crate::constraint_system::Ratio>; 2],
)> {
    use crate::nurbs_volume::rational;
    let v = parent;
    let mut ranges = [[0usize; 2]; 2];
    let mut knots: [Vec<crate::constraint_system::Ratio>; 2] = [Vec::new(), Vec::new()];
    for (k, &t) in tangents.iter().enumerate() {
        let p = v.degrees[t];
        let all: Vec<Q> = v.knots[t].iter().map(|x| rational(*x)).collect();
        let [a, b] = domain[k].map(rational);
        let below = |x: &Q| all.iter().filter(|y| *y < x).count();
        let start = if a == all[0] { 0 } else { below(&a) - 1 };
        ranges[k] = [start, below(&b) - 1];
        let mut list = vec![domain[k][0]; p + 1];
        list.extend(
            v.knots[t]
                .iter()
                .filter(|x| rational(**x) > a && rational(**x) < b)
                .copied(),
        );
        list.extend(vec![domain[k][1]; p + 1]);
        knots[k] = list;
    }
    let shape = v.shape;
    let fixed = if upper { shape[axis] - 1 } else { 0 };
    let mut controls = Vec::new();
    for m in ranges[0][0]..=ranges[0][1] {
        for n in ranges[1][0]..=ranges[1][1] {
            let mut idx = [0usize; 3];
            idx[axis] = fixed;
            idx[tangents[0]] = m;
            idx[tangents[1]] = n;
            controls.push(v.controls[(idx[0] * shape[1] + idx[1]) * shape[2] + idx[2]]);
        }
    }
    Ok((
        [v.degrees[tangents[0]], v.degrees[tangents[1]]],
        controls,
        knots,
    ))
}

/// Refine a temporary parent so every boundary-region rectangle is aligned
/// with extracted Bezier cells. Persistent parents and their interfaces are
/// left unchanged.
fn refine_boundary_region_limits(
    parent: &crate::nurbs_volume::NurbsVolume,
    regions: &[&super::DesignBoundaryRegion],
) -> Result<crate::nurbs_volume::NurbsVolume> {
    use crate::nurbs_volume::rational;
    let mut refined = parent.clone();
    let domain = refined.domain().map_err(|_| "parent domain")?;
    for region in regions {
        let r = &region.region;
        let tangents: [usize; 2] = match r.axis {
            0 => [1, 2],
            1 => [0, 2],
            _ => [0, 1],
        };
        for (k, &axis) in tangents.iter().enumerate() {
            for bound in &r.domain[k] {
                let value = rational(*bound);
                if value < rational(domain[axis][0]) || value > rational(domain[axis][1]) {
                    return Err("boundary region outside parent domain");
                }
                if value == rational(domain[axis][0]) || value == rational(domain[axis][1]) {
                    continue;
                }
                let multiplicity = refined.knots[axis]
                    .iter()
                    .filter(|knot| rational(**knot) == value)
                    .count();
                if multiplicity < refined.degrees[axis] {
                    refined = refined
                        .insert_knot(axis, *bound, refined.degrees[axis])
                        .map_err(|_| "boundary region limit insertion")?;
                }
            }
        }
    }
    Ok(refined)
}

/// Split a boundary curve at interior knots on the corresponding neighbour
/// trace. `fixed` gives the two constant parent parameters of this edge.
/// All intervals refer to the original parent chart, even after extraction.
fn interface_edge_cuts(
    body: &NurbsBody,
    parent: &crate::nurbs_volume::NurbsVolume,
    domain: &[[crate::constraint_system::Ratio; 2]; 3],
    along: usize,
    fixed: &[Q; 3],
    interval: &[Q; 2],
    reverse: bool,
) -> Result<Vec<Q>> {
    use crate::nurbs_volume::rational;
    let mut cuts = BTreeSet::new();
    for link in &body.interfaces {
        for forward in [true, false] {
            let (neighbour_face, our_face) = if forward {
                (&link.first, &link.second)
            } else {
                (&link.second, &link.first)
            };
            if our_face.parent_id != parent.id
                || our_face.axis == along
                || fixed[our_face.axis] != rational(domain[our_face.axis][our_face.upper as usize])
            {
                continue;
            }
            let tangents: Vec<_> = (0..3).filter(|a| *a != our_face.axis).collect();
            let local = usize::from(tangents[1] == along);
            let across = &fixed[tangents[1 - local]];
            let [lo, hi] = our_face.domain[1 - local].map(rational);
            if across < &lo || across > &hi {
                continue;
            }
            let neighbour = body.parent(&neighbour_face.parent_id)?;
            let other: Vec<_> = (0..3).filter(|a| *a != neighbour_face.axis).collect();
            let source = if link.orientation.swap {
                1 - local
            } else {
                local
            };
            // Multiplicity does not create another intersection. Transport
            // each distinct knot once, including partial interface bounds.
            let mut last = None;
            for value in neighbour.knots[other[source]]
                .iter()
                .chain(&neighbour_face.domain[source])
            {
                if last == Some(value) {
                    continue;
                }
                last = Some(value);
                let Some((_, target)) =
                    super::views::transport(link, forward, source, &rational(*value))
                else {
                    continue;
                };
                if interval[0] < target && target < interval[1] {
                    let t = (target - &interval[0]) / (&interval[1] - &interval[0]);
                    cuts.insert(if reverse { Q::one() - t } else { t });
                }
            }
        }
    }
    Ok(cuts.into_iter().collect())
}

impl NurbsBody {
    /// Closed boundary shell of the design regions, one face per Bézier
    /// cell of each region's parent, T junctions split on straight sides.
    pub(crate) fn split_edge_shell(&self) -> Result<BoundaryShell> {
        Ok(self.split_edge_shell_regions()?.0)
    }

    /// The split-edge shell (before cap faces are grouped) and the design
    /// boundary region of each of its faces.
    pub(crate) fn split_edge_shell_regions(&self) -> Result<(BoundaryShell, Vec<usize>)> {
        let raw = self.split_raw_faces()?;
        let regions = raw.iter().map(|f| f.region).collect();
        let mut shell = sew(raw)?;
        if shell.components.len() > 1 {
            self.classify_shells(&mut shell)?;
        }
        Ok((shell, regions))
    }

    // A connected material domain has one exterior. A vertex lying strictly
    // beyond every other component's control hull cannot be on a cavity.
    // The test is sufficient only. Refuse ambiguous nested shells.
    fn classify_shells(&self, shell: &mut BoundaryShell) -> Result<()> {
        let ids = self
            .parents
            .iter()
            .enumerate()
            .map(|(i, p)| (&p.id, i))
            .collect::<BTreeMap<_, _>>();
        let mut adjacency = (0..ids.len())
            .map(|i| (i, Vec::new()))
            .collect::<BTreeMap<_, _>>();
        for link in &self.interfaces {
            let a = *ids
                .get(&link.first.parent_id)
                .ok_or("missing shell parent")?;
            let b = *ids
                .get(&link.second.parent_id)
                .ok_or("missing shell parent")?;
            adjacency.entry(a).or_default().push(b);
            adjacency.entry(b).or_default().push(a);
        }
        if ids.is_empty() {
            return Err("empty shell body");
        }
        if reachable(0, &adjacency).len() != ids.len() {
            return Ok(());
        }
        for axis in 0..3 {
            for sign in [-1, 1] {
                let mut bounds = Vec::new();
                for (i, c) in shell.components.iter().enumerate() {
                    let bound = c
                        .iter()
                        .flat_map(|&f| &shell.faces[f].controls)
                        .map(|p| Q::new((i128::from(p[axis]) * sign).into(), p[3].into()))
                        .max()
                        .ok_or("empty shell component")?;
                    bounds.push((bound, i));
                }
                bounds.sort();
                let (_, i) = bounds.pop().ok_or("missing exterior shell")?;
                let (limit, _) = bounds.last().ok_or("missing inner shell")?;
                let outside = shell.components[i]
                    .iter()
                    .flat_map(|&f| &shell.faces[f].loop_edges)
                    .flat_map(|&(e, _)| shell.edges[e].vertices)
                    .any(|v| {
                        let p = shell.vertices[v];
                        Q::new(p[axis].into(), p[3].into()) * Q::from_integer(sign.into()) > *limit
                    });
                if outside {
                    shell.components.swap(0, i);
                    shell.exterior_count = 1;
                    return Ok(());
                }
            }
        }
        Err("exterior shell not separated by control bounds")
    }

    fn split_raw_faces(&self) -> Result<Vec<RawFace>> {
        use crate::nurbs_volume::rational;
        let mut raw = Vec::new();
        for parent in &self.parents {
            let parent_regions: Vec<_> = self
                .boundary_regions
                .iter()
                .filter(|region| region.region.parent_id == parent.id)
                .collect();
            let domain = parent.domain().map_err(|_| "parent domain")?;
            let refined = refine_boundary_region_limits(parent, &parent_regions)?;
            let cells = refined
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
                let end = domain[r.axis][usize::from(r.upper)];
                // Cells of the region: (cell domain in the tangent axes, net).
                let mut members = Vec::new();
                for (c, cell) in cells.iter().enumerate() {
                    let inside = tangents.iter().enumerate().all(|(k, &axis)| {
                        rational(r.domain[k][0]) <= rational(cell.domain[axis][0])
                            && rational(cell.domain[axis][1]) <= rational(r.domain[k][1])
                    });
                    if cell.domain[r.axis][usize::from(r.upper)] != end || !inside {
                        continue;
                    }
                    let d = tangents.map(|a| cell.domain[a].map(rational));
                    members.push((c, d, extract(&cell.block, r.axis, r.upper)));
                }
                if members.is_empty() {
                    return Err("boundary region has no extracted cells");
                }
                let lo = [rational(r.domain[0][0]), rational(r.domain[1][0])];
                let hi = [rational(r.domain[0][1]), rational(r.domain[1][1])];
                let covered = members.iter().fold(Q::zero(), |sum, (_, d, _)| {
                    sum + (&d[0][1] - &d[0][0]) * (&d[1][1] - &d[1][0])
                });
                let expected = (&hi[0] - &lo[0]) * (&hi[1] - &lo[1]);
                if covered != expected {
                    return Err("boundary region cell coverage is incomplete");
                }
                // Boundary pieces in loop order: v = lo along u, u = hi along
                // v, v = hi backwards, u = lo backwards.
                let mut ring = Vec::new();
                let mut slots = Vec::new();
                for side in 0..4 {
                    let (k, at_hi) = [(1, false), (0, true), (1, true), (0, false)][side];
                    let bound = if at_hi { &hi[k] } else { &lo[k] };
                    let mut on: Vec<_> = members
                        .iter()
                        .filter(|(_, d, _)| &d[k][usize::from(at_hi)] == bound)
                        .collect();
                    on.sort_by(|a, b| a.1[1 - k][0].cmp(&b.1[1 - k][0]));
                    if side >= 2 {
                        on.reverse();
                    }
                    for (_, d, (degrees, controls)) in on {
                        let [p, q] = *degrees;
                        let at = |i: usize, j: usize| controls[i * (q + 1) + j];
                        let curve: Vec<[i64; 4]> = match side {
                            0 => (0..=p).map(|i| at(i, 0)).collect(),
                            1 => (0..=q).map(|j| at(p, j)).collect(),
                            2 => (0..=p).rev().map(|i| at(i, q)).collect(),
                            _ => (0..=q).rev().map(|j| at(0, j)).collect(),
                        };
                        let along = tangents[1 - k];
                        let mut fixed = std::array::from_fn(|_| Q::zero());
                        fixed[r.axis] = rational(end);
                        fixed[tangents[k]] = bound.clone();
                        let cuts = interface_edge_cuts(
                            self,
                            parent,
                            &domain,
                            along,
                            &fixed,
                            &d[1 - k],
                            side >= 2,
                        )?;
                        if cuts.is_empty() || canonical_straight_segment(&curve)?.is_some() {
                            ring.push(curve);
                            slots.push(side);
                        } else {
                            for subcurve in pieces(&curve, &cuts)? {
                                ring.push(subcurve);
                                slots.push(side);
                            }
                        }
                    }
                }
                let same_sense = r.upper ^ (r.axis == 1);
                if !same_sense {
                    ring.reverse();
                    // Same side numbering as a reversed four-sided loop.
                    slots = slots.iter().rev().map(|s| 3 - s).collect();
                    for curve in &mut ring {
                        curve.reverse();
                    }
                }
                let (degrees, controls, knots, block) = if members.len() == 1 {
                    let (c, _, (degrees, controls)) = &members[0];
                    (
                        *degrees,
                        controls.clone(),
                        None,
                        format!("{}#{c}", parent.id),
                    )
                } else {
                    let (degrees, controls, knots) =
                        region_surface(&refined, r.axis, r.upper, tangents, &r.domain)?;
                    (
                        degrees,
                        controls,
                        Some(knots),
                        format!("{}#r{index}", parent.id),
                    )
                };
                raw.push(RawFace {
                    region: index,
                    feature: region.feature.clone(),
                    block,
                    side: format!("{}{}", ["u", "v", "w"][r.axis], u8::from(r.upper)),
                    degrees,
                    controls,
                    ring,
                    slots,
                    same_sense,
                    knots,
                });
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
    // A vertex on an axis-aligned segment shares both transverse
    // coordinates. Index the exact rationals once, including T vertices.
    let mut columns = BTreeMap::<_, Vec<usize>>::new();
    for (i, p) in points.iter().enumerate() {
        for k in 0..3 {
            columns
                .entry((k, &p[(k + 1) % 3], &p[(k + 2) % 3]))
                .or_default()
                .push(i);
        }
    }
    let all: Vec<_> = (0..points.len()).collect();
    let mut edges: Vec<ShellEdge> = Vec::new();
    let mut by_ends: BTreeMap<[usize; 2], Vec<usize>> = BTreeMap::new();
    let mut uses: Vec<Vec<(usize, bool)>> = Vec::new();
    let mut faces = Vec::new();
    for face in raw {
        let mut loop_edges = Vec::new();
        let mut loop_sides = Vec::new();
        for (curve, &slot) in face.ring.iter().zip(&face.slots) {
            let original_a = intern_vertex(curve[0], &mut vertices, &mut vertex_index)?;
            let original_b =
                intern_vertex(*curve.last().unwrap(), &mut vertices, &mut vertex_index)?;
            if original_a == original_b {
                continue; // collapsed side
            }
            let straight = canonical_straight_segment(curve)?;
            let sewing_curve = straight
                .as_ref()
                .map_or_else(|| curve.clone(), |segment| segment.controls.to_vec());
            let a = intern_vertex(sewing_curve[0], &mut vertices, &mut vertex_index)?;
            let b = intern_vertex(
                *sewing_curve.last().ok_or("empty boundary edge")?,
                &mut vertices,
                &mut vertex_index,
            )?;
            let mut interior: Vec<(Q, usize)> = match &straight {
                Some(segment) => (0..3)
                    .find_map(|k| {
                        let (u, v) = ((k + 1) % 3, (k + 2) % 3);
                        (points[a][u] == points[b][u] && points[a][v] == points[b][v])
                            .then(|| &columns[&(k, &points[a][u], &points[a][v])])
                    })
                    .unwrap_or(&all)
                    .iter()
                    .copied()
                    .filter(|&v| v != a && v != b)
                    .filter(|&v| {
                        (0..3).all(|k| {
                            let x = &points[v][k];
                            let (lo, hi) = (&points[a][k], &points[b][k]);
                            lo.min(hi) <= x && x <= lo.max(hi)
                        })
                    })
                    .filter_map(|v| segment.parameter_of(&points[v]).map(|t| (t, v)))
                    .collect(),
                None => Vec::new(),
            };
            interior.sort();
            let cuts: Vec<Q> = interior.iter().map(|(t, _)| t.clone()).collect();
            let chain: Vec<usize> = std::iter::once(a)
                .chain(interior.iter().map(|(_, v)| *v))
                .chain(std::iter::once(b))
                .collect();
            for (k, piece) in pieces(&sewing_curve, &cuts)?.into_iter().enumerate() {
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
            knots: face.knots,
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
    use crate::boundary_shell::ShellFace;

    /// Cox-de Boor basis values of degree `p` on `knots` at `t`.
    fn basis(knots: &[f64], p: usize, t: f64) -> Vec<f64> {
        let n = knots.len() - p - 1;
        let t = t.min(knots[knots.len() - 1] - 1e-12);
        let mut b: Vec<f64> = (0..knots.len() - 1)
            .map(|i| f64::from(u8::from(knots[i] <= t && t < knots[i + 1])))
            .collect();
        for d in 1..=p {
            for i in 0..knots.len() - 1 - d {
                let l = knots[i + d] - knots[i];
                let r = knots[i + d + 1] - knots[i + 1];
                let a = if l > 0.0 {
                    (t - knots[i]) / l * b[i]
                } else {
                    0.0
                };
                let c = if r > 0.0 {
                    (knots[i + d + 1] - t) / r * b[i + 1]
                } else {
                    0.0
                };
                b[i] = a + c;
            }
        }
        b.truncate(n);
        b
    }

    /// Point at relative parameters `(a, b)` in `[0, 1]^2` of the face.
    fn eval(f: &ShellFace, a: f64, b: f64) -> [f64; 3] {
        let [p, q] = f.degrees;
        let knots: [Vec<f64>; 2] = match &f.knots {
            Some(k) => k.clone().map(|v| {
                v.iter()
                    .map(|x| x.numerator() as f64 / x.denominator() as f64)
                    .collect()
            }),
            None => [p, q].map(|d| {
                (0..2 * (d + 1))
                    .map(|i| f64::from(u8::from(i > d)))
                    .collect()
            }),
        };
        let at = |k: &[f64], s: f64| k[0] + s * (k[k.len() - 1] - k[0]);
        let (bu, bv) = (
            basis(&knots[0], p, at(&knots[0], a)),
            basis(&knots[1], q, at(&knots[1], b)),
        );
        let nv = bv.len();
        let mut h = [0.0; 4];
        for (i, x) in bu.iter().enumerate() {
            for (j, y) in bv.iter().enumerate() {
                for k in 0..4 {
                    h[k] += x * y * f.controls[i * nv + j][k] as f64;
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
            let s = eval(f, 0.5, 0.5);
            let da = eval(f, 0.5001, 0.5);
            let db = eval(f, 0.5, 0.5001);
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
