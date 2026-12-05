//! Faces of the arrangement formed by the contours and the cuts.
//!
//! Nodes are exact points; edges are exact homogeneous Bézier pieces. The
//! cyclic order of edges around a node and the selection of bounded faces
//! use floating tangents and areas (selection only); the pieces bounding
//! each face are the exact pieces of the contours and the cuts.

use super::cuts::Cut;
use super::geometry::*;
use super::Contour;
use crate::exact::bezier::Q;
use std::collections::BTreeMap;

/// What a face side is made of: a contour piece (with its design entity) or
/// a cut. Read by the serialization of design faces (phase 2).
#[derive(Clone, Debug)]
#[allow(dead_code)]
pub(crate) enum Origin {
    Contour {
        contour: usize,
        entity: String,
        /// Source span and its parameter interval, along the contour.
        source: Option<(usize, [Q; 2])>,
    },
    Cut,
}

#[derive(Clone, Debug)]
pub(crate) struct Edge {
    pub from: usize,
    pub to: usize,
    pub controls: Vec<H>,
    pub origin: Origin,
}

/// A face traversed with the material on its left.
#[derive(Clone, Debug)]
pub(crate) struct Face {
    /// Half-edges in boundary order (`2 e`, or `2 e + 1` when reversed).
    pub cycle: Vec<usize>,
    /// Edge pieces in boundary order, each oriented along the boundary.
    pub sides: Vec<(Vec<H>, Origin)>,
    /// Floating interior point (selection only).
    pub probe: [f64; 2],
}

pub(crate) struct Arrangement {
    #[allow(dead_code)]
    pub nodes: Vec<P>,
    pub edges: Vec<Edge>,
}

pub(crate) fn arrangement(contours: &[Contour], cuts: &[Cut]) -> Arrangement {
    let mut index: BTreeMap<P, usize> = BTreeMap::new();
    let mut nodes = Vec::new();
    let mut node = |p: P, nodes: &mut Vec<P>| -> usize {
        *index.entry(p.clone()).or_insert_with(|| {
            nodes.push(p);
            nodes.len() - 1
        })
    };
    let mut edges = Vec::new();
    for (c, contour) in contours.iter().enumerate() {
        for piece in &contour.pieces {
            let from = node(affine(&piece.controls[0]), &mut nodes);
            let to = node(affine(piece.controls.last().unwrap()), &mut nodes);
            edges.push(Edge {
                from,
                to,
                controls: piece.controls.clone(),
                origin: Origin::Contour {
                    contour: c,
                    entity: piece.entity.clone(),
                    source: piece.source.clone(),
                },
            });
        }
    }
    for cut in cuts {
        let from = node(cut.from.clone(), &mut nodes);
        let to = node(cut.to.clone(), &mut nodes);
        edges.push(Edge {
            from,
            to,
            controls: segment(&cut.from, &cut.to),
            origin: Origin::Cut,
        });
    }
    Arrangement { nodes, edges }
}

fn oriented(controls: &[H], forward: bool) -> Vec<H> {
    if forward {
        controls.to_vec()
    } else {
        controls.iter().rev().cloned().collect()
    }
}

/// Outgoing floating direction of an oriented piece at its start.
fn direction(controls: &[H]) -> f64 {
    let a = float_point(&affine(&controls[0]));
    // The chord to a nearby point separates a curve leaving tangentially to
    // another piece by its curvature (a line and a tangent arc).
    let b = if controls.len() == 2 {
        float_point(&affine(&controls[1]))
    } else {
        evaluate(controls, 1e-3)
    };
    (b[1] - a[1]).atan2(b[0] - a[0])
}

impl Arrangement {
    /// Half-edge `h`: start node, end node and its oriented piece.
    fn half(&self, h: usize) -> (usize, usize, Vec<H>) {
        let e = &self.edges[h / 2];
        let forward = h % 2 == 0;
        let (from, to) = if forward {
            (e.from, e.to)
        } else {
            (e.to, e.from)
        };
        (from, to, oriented(&e.controls, forward))
    }

    fn face(&self, cycle: Vec<usize>, probe: [f64; 2]) -> Face {
        let sides = cycle
            .iter()
            .map(|&h| (self.half(h).2, self.edges[h / 2].origin.clone()))
            .collect();
        Face {
            cycle,
            sides,
            probe,
        }
    }

    /// A face boundary visits each node once (the face is a disk).
    pub(crate) fn is_simple(&self, face: &Face) -> bool {
        let mut seen = std::collections::BTreeSet::new();
        face.cycle.iter().all(|&h| seen.insert(self.half(h).0))
    }

    /// Union of two faces sharing exactly one cut edge, as one face.
    pub(crate) fn merge(&self, f: &Face, g: &Face) -> Option<Face> {
        let shared: Vec<usize> = f
            .cycle
            .iter()
            .copied()
            .filter(|h| g.cycle.contains(&(h ^ 1)))
            .collect();
        let [h] = shared[..] else {
            return None;
        };
        if !matches!(self.edges[h / 2].origin, Origin::Cut) {
            return None;
        }
        let after = |cycle: &[usize], h: usize| -> Vec<usize> {
            let k = cycle.iter().position(|&x| x == h).unwrap();
            (1..cycle.len())
                .map(|i| cycle[(k + i) % cycle.len()])
                .collect()
        };
        let mut cycle = after(&f.cycle, h);
        cycle.extend(after(&g.cycle, h ^ 1));
        let union = self.face(cycle, f.probe);
        self.is_simple(&union).then_some(union)
    }
}

/// Bounded faces, each traversed counterclockwise.
pub(crate) fn faces(arrangement: &Arrangement) -> Vec<Face> {
    // Half-edge h = 2 e (+ 1 when reversed).
    let half = |h: usize| {
        let e = &arrangement.edges[h / 2];
        let forward = h % 2 == 0;
        let (from, to) = if forward {
            (e.from, e.to)
        } else {
            (e.to, e.from)
        };
        (from, to, oriented(&e.controls, forward))
    };
    let mut around: BTreeMap<usize, Vec<(f64, usize)>> = BTreeMap::new();
    for h in 0..2 * arrangement.edges.len() {
        let (from, _, controls) = half(h);
        around
            .entry(from)
            .or_default()
            .push((direction(&controls), h));
    }
    for list in around.values_mut() {
        list.sort_by(|a, b| a.0.partial_cmp(&b.0).unwrap());
    }
    let mut used = vec![false; 2 * arrangement.edges.len()];
    let mut out = Vec::new();
    for start in 0..used.len() {
        if used[start] {
            continue;
        }
        let mut cycle = Vec::new();
        let mut h = start;
        while !used[h] {
            used[h] = true;
            cycle.push(h);
            let (_, to, _) = half(h);
            let twin = h ^ 1;
            let list = &around[&to];
            let position = list.iter().position(|&(_, g)| g == twin).unwrap();
            // Next edge: the one just clockwise of the twin (face on the left).
            h = list[(position + list.len() - 1) % list.len()].1;
        }
        let pieces: Vec<Vec<H>> = cycle.iter().map(|&h| half(h).2).collect();
        let polyline: Vec<[f64; 2]> = pieces
            .iter()
            .flat_map(|c| {
                let s = samples(c, 16);
                s[..s.len() - 1].to_vec()
            })
            .collect();
        let n = polyline.len();
        let area: f64 = (0..n)
            .map(|i| {
                let (a, b) = (polyline[i], polyline[(i + 1) % n]);
                a[0] * b[1] - b[0] * a[1]
            })
            .sum::<f64>()
            / 2.0;
        if area <= 0.0 {
            continue;
        }
        // Probe: slightly to the left of the middle of the first piece.
        let (a, b) = (evaluate(&pieces[0], 0.49), evaluate(&pieces[0], 0.51));
        let t = [b[0] - a[0], b[1] - a[1]];
        let norm = (t[0] * t[0] + t[1] * t[1]).sqrt().max(1e-300);
        let size = area.sqrt() * 1e-4;
        let mid = evaluate(&pieces[0], 0.5);
        let probe = [mid[0] - t[1] / norm * size, mid[1] + t[0] / norm * size];
        out.push(arrangement.face(cycle, probe));
    }
    out
}
