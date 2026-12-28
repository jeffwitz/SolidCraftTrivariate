//! Analysis-only targets on trace spans. Work on one height interval at a
//! time so disjoint floors do not create false vertical corners.
use super::*;
use traces::{Segment, Traces};

#[derive(Debug)]
pub struct Targets {
    pub caps: BTreeSet<solve::Cap>,
    pub walls: Vec<(usize, usize, [f64; 2], Interval)>,
    pub reentrant: bool,
}

type Tangent = [Q; 2];
fn tangent(c: &Cell, side: usize, t: &Q) -> Tangent {
    let a = traces::sample(c, side, 3, t);
    // Exact derivative of the homogeneous cubic at a rational station.
    let mut d = std::array::from_fn::<_, 3, _>(|_| int(0));
    for i in 0..4 {
        let mut f = int(0);
        for j in (0..4).filter(|&j| j != i) {
            let mut s = int(3) / int(i as i128 - j as i128);
            for k in (0..4).filter(|&k| k != j && k != i) {
                s *= (t * int(3) - int(k as i128)) / int(i as i128 - k as i128);
            }
            f += s;
        }
        let h = &c.net[index(3, side / 2, side % 2, i)];
        for j in 0..3 {
            d[j] += &f * &h[j];
        }
    }
    [0, 1].map(|j| &d[j] * &a[2] - &a[j] * &d[2])
}

struct Edge<'a> {
    cell: &'a Cell,
    side: usize,
    seg: &'a Segment,
}
impl Edge<'_> {
    fn direction(&self, end: usize) -> Tangent {
        let mut v = tangent(self.cell, self.side, &self.seg.domain[end]);
        if matches!(self.side, 0 | 3) {
            v = v.map(|x| -x)
        }
        v
    }
}

impl Targets {
    pub fn classify(&self, cells: &[Cell], tr: &Traces) -> Result<shoulder::Shoulder> {
        let mut out = shoulder::Shoulder {
            local: true,
            ..Default::default()
        };
        let mut owners: BTreeMap<usize, Vec<Edge>> = BTreeMap::new();
        for (c, edges) in cells.iter().zip(tr.edges.chunks_exact(4)) {
            for (s, segments) in edges.iter().enumerate() {
                for seg in segments {
                    owners.entry(seg.root).or_default().push(Edge {
                        cell: c,
                        side: s,
                        seg,
                    });
                }
            }
        }
        let mut endpoints: BTreeMap<(usize, Interval), usize> = BTreeMap::new();
        for &(i, s, span, ref z) in &self.walls {
            out.levels.extend(z.clone());
            let mut found = false;
            for e in &tr.edges[4 * i + s] {
                if e.range[1] <= span[0] || e.range[0] >= span[1] {
                    continue;
                }
                if e.range[0] < span[0] || e.range[1] > span[1] {
                    return Err("support splits a trace interval".into());
                }
                found = true;
                out.mark(e);
                for j in [0, 3] {
                    *endpoints.entry((e.ids[j], z.clone())).or_default() += 1;
                }
            }
            if !found {
                return Err("missing support segment".into());
            }
        }
        out.corners.extend(
            endpoints
                .iter()
                .filter(|(_, count)| **count == 1)
                .map(|((id, _), _)| *id),
        );
        for group in owners.values() {
            for edge in group {
                let c = edge.cell;
                for k in [0, 1] {
                    let z = &c.z[k];
                    // Interior sides of a clamped patch have two owners, even
                    // when they are distinct spans of the same volume.
                    if self.caps.contains(&(c.parent, k == 1))
                        && group
                            .iter()
                            .filter(|e| {
                                e.cell.z[k] == *z && self.caps.contains(&(e.cell.parent, k == 1))
                            })
                            .count()
                            == 1
                    {
                        out.mark(edge.seg);
                        out.levels.insert(z.clone());
                    }
                    if self.reentrant && group.iter().any(|e| e.cell.z[0] < *z && *z < e.cell.z[1])
                    {
                        out.mark(edge.seg);
                        out.levels.insert(z.clone());
                    }
                }
            }
        }
        if self.reentrant {
            vertical(cells, &owners, &mut out)?;
        }
        Ok(out)
    }
}

fn vertical(
    cells: &[Cell],
    owners: &BTreeMap<usize, Vec<Edge>>,
    out: &mut shoulder::Shoulder,
) -> Result<()> {
    let levels: BTreeSet<_> = cells.iter().flat_map(|c| c.z.clone()).collect();
    for pair in levels.into_iter().collect::<Vec<_>>().windows(2) {
        let mut vertices: BTreeMap<usize, [Option<(&Edge, usize)>; 2]> = BTreeMap::new();
        for edges in owners.values() {
            let mut active = edges
                .iter()
                .filter(|e| e.cell.z[0] <= pair[0] && pair[1] <= e.cell.z[1]);
            let Some(e) = active.next() else { continue };
            if active.next().is_some() {
                continue;
            }
            for k in [0, 1] {
                let end = if matches!(e.side, 0 | 3) { 1 - k } else { k };
                let id = e.seg.ids[3 * end];
                if vertices.entry(id).or_default()[k]
                    .replace((e, end))
                    .is_some()
                {
                    return Err("nonmanifold section".into());
                }
            }
        }
        for (id, [outgoing, incoming]) in vertices {
            let (a, i) = incoming.ok_or("open wall loop")?;
            let (b, j) = outgoing.ok_or("open wall loop")?;
            let u = a.direction(i);
            let v = b.direction(j);
            if &u[0] * &v[1] < &u[1] * &v[0] {
                out.corners.insert(id);
            }
        }
    }
    Ok(())
}
