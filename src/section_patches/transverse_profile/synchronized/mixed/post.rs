//! Offline cubic U-spline extraction on a conforming copy of a mixed sweep.
//! The output owns its geometry. Only provenance indices refer to the input.
use super::{bernstein_to_power, bezier, mul, Atlas, Kind, Result, Q};
use num_traits::{One, Zero};
use std::collections::{BTreeMap, BTreeSet};

mod compatible;
pub use compatible::{GlobalNet, Layout};
mod extraction;
pub mod jets;
mod mesh;
pub(super) mod sector;
pub mod wall_junction;

pub type H = [Q; 4];
pub type Window = [[Q; 2]; 2];
pub type Row = Vec<(usize, Q)>;

#[derive(Clone)]
pub struct Element {
    pub parent: usize,
    pub kind: Kind,
    pub window: Window,
    pub first: usize,
}
#[derive(Clone)]
pub struct Face {
    pub pair: [usize; 2],
    pub axis: usize,
    pub order: usize,
    /// Fraction of the combined normal length occupied by the left element.
    pub left: Q,
}
impl Face {
    fn new(i: usize, j: usize, axis: usize) -> Self {
        Self {
            pair: [i, j],
            axis,
            order: 0,
            left: Q::new(1.into(), 2.into()),
        }
    }
}
#[derive(Clone)]
pub struct Mesh {
    elements: Vec<Element>,
    faces: Vec<Face>,
    points: Vec<H>,
}
pub struct Spline {
    pub elements: Vec<Element>,
    pub faces: Vec<Face>,
    pub controls: Vec<H>,
    pub rows: Vec<Row>,
    pub c0_dimension: usize,
}
impl Spline {
    pub fn bernstein(&self, e: &Element) -> Vec<H> {
        self.rows[e.first..e.first + e.len()]
            .iter()
            .map(|r| apply(&self.controls, r))
            .collect()
    }
}

impl Element {
    pub fn len(&self) -> usize {
        if self.kind == Kind::Hex {
            64
        } else {
            40
        }
    }
    // Both sides use increasing sweep, height and depth on their traces.
    fn face(&self, axis: usize, high: bool) -> Result<Vec<usize>> {
        let side = if high { 3 } else { 0 };
        let mut ids = vec![];
        match self.kind {
            Kind::Hex => {
                let stride = [16, 4, 1][axis];
                ids.extend((0..64).filter(|i| i / stride % 4 == side));
            }
            Kind::Prism { right } => {
                let rev = |i: usize| if right { 3 - i } else { i };
                let start = |i: usize| i * (i + 1) / 2;
                if axis == 2 {
                    ids.extend((0..10).map(|i| 4 * i + side))
                } else {
                    if axis == 0 && high == right {
                        return Err("post_missing_prism_face");
                    }
                    for k in 0..4 {
                        let i = if axis == 0 { 3 } else { rev(k) };
                        let j = if axis == 0 {
                            rev(k)
                        } else if high != right {
                            i
                        } else {
                            0
                        };
                        ids.extend((0..4).map(|z| 4 * (start(i) + j) + z));
                    }
                }
            }
        }
        Ok(ids.into_iter().map(|i| self.first + i).collect())
    }
}

pub fn prepare(a: &Atlas, budget: usize) -> Result<Mesh> {
    from_cells(&a.cells, &a.joins, &a.frame, budget)
}

fn root(ids: &mut [usize], mut i: usize) -> usize {
    while ids[i] != i {
        ids[i] = ids[ids[i]];
        i = ids[i]
    }
    i
}

impl Mesh {
    // One trace index per connected material site. Never weld by position.
    fn glue(&self) -> Result<Vec<usize>> {
        let mut seen = BTreeSet::new();
        let mut ids: Vec<_> = (0..self.points.len()).collect();
        for f in &self.faces {
            let [l, r] = f.pair;
            for (s, i) in f.pair.iter().enumerate() {
                if !seen.insert((*i, f.axis, s)) {
                    return Err("post_nonmanifold");
                }
            }
            let a = self.elements[l].face(f.axis, true)?;
            let b = self.elements[r].face(f.axis, false)?;
            if a.len() != b.len() {
                return Err("post_shape");
            }
            for (i, j) in a.into_iter().zip(b) {
                if self.points[i] != self.points[j] {
                    return Err("post_homogeneous_trace");
                }
                let (x, y) = (root(&mut ids, i), root(&mut ids, j));
                ids[y] = x;
            }
        }
        for i in 0..ids.len() {
            ids[i] = root(&mut ids, i);
        }
        Ok(ids)
    }

    pub fn extract(self) -> Result<Spline> {
        let ids = self.glue()?;
        let mut sequence: Vec<_> = (0..self.faces.len()).collect();
        sequence.sort_by_key(|&i| self.faces[i].axis);
        self.extract_ordered(ids, sequence)
    }

    fn extract_ordered(mut self, ids: Vec<usize>, sequence: Vec<usize>) -> Result<Spline> {
        let regular = stars(&self.elements, &ids);
        let mut incident = BTreeMap::<usize, Vec<usize>>::new();
        for (i, e) in self.elements.iter().enumerate() {
            if e.kind == Kind::Hex {
                for k in CORNERS {
                    incident.entry(ids[e.first + k]).or_default().push(i);
                }
            }
        }
        let mut reserved = vec![None; self.elements.len()];
        let mut metrics: [Metric; 3] = std::array::from_fn(|axis| {
            let mut metric = Metric::new(self.elements.len());
            for f in self.faces.iter().filter(|f| f.axis != axis) {
                metric.link(f.pair, Q::one());
            }
            metric
        });
        for index in sequence {
            let f = &mut self.faces[index];
            let axis = f.axis;
            let metric = &mut metrics[axis];
            let d = STRIDE[axis];
            let [a, b] = f.pair.map(|i| &self.elements[i]);
            if a.kind != Kind::Hex || b.kind != Kind::Hex {
                continue;
            }
            let i = a.first + 3 * d;
            let corners: Vec<_> = CORNERS
                .into_iter()
                .filter(|k| k / d % 4 == 0)
                .map(|k| ids[i + k])
                .collect();
            if corners.iter().any(|k| !regular.contains(k)) {
                continue;
            }
            // Keep the entire stars of perpendicular smooth faces
            // disjoint. A transverse crease then ends each ribbon.
            let cells = || corners.iter().flat_map(|k| incident[k].iter().copied());
            if cells().any(|j| reserved[j].is_some_and(|v| v != axis)) {
                continue;
            }
            let Some(t) = ratio(&self.points, i, b.first, d) else {
                continue;
            };
            let (one, two) = smooth(&self.points, i, b.first, &t, d);
            if !one || !metric.link(f.pair, &t / (Q::one() - &t)) {
                continue;
            }
            for j in cells() {
                reserved[j] = Some(axis);
            }
            f.left = t;
            f.order = if two { 2 } else { 1 };
        }
        extraction::build(self, ids)
    }
}

const STRIDE: [usize; 3] = [16, 4, 1];
const CORNERS: [usize; 8] = [0, 3, 12, 15, 48, 51, 60, 63];

// Weighted components of chart intervals. Parallel neighbours have
// identical lengths. Keep a smooth joint only if every cycle closes.
struct Metric(Vec<(usize, Q)>);
impl Metric {
    fn new(n: usize) -> Self {
        Self((0..n).map(|i| (i, Q::one())).collect())
    }
    fn find(&mut self, i: usize) -> (usize, Q) {
        let (mut j, mut v) = self.0[i].clone();
        while self.0[j].0 != j {
            v *= &self.0[j].1;
            j = self.0[j].0;
        }
        self.0[i] = (j, v.clone());
        (j, v)
    }
    fn link(&mut self, [l, r]: [usize; 2], ratio: Q) -> bool {
        let (i, u) = self.find(l);
        let (j, v) = self.find(r);
        if i == j {
            return u == v * ratio;
        }
        self.0[i] = (j, ratio * v / u);
        true
    }
}

// Mark only complete Cartesian stars. One missing quadrant of an interior
// star, a repeated octant or a prism forces a crease at all incident faces.
fn stars(el: &[Element], ids: &[usize]) -> BTreeSet<usize> {
    let mut occ = BTreeMap::<usize, u16>::new();
    for e in el {
        if e.kind != Kind::Hex {
            for id in &ids[e.first..e.first + 40] {
                *occ.entry(*id).or_default() |= 256;
            }
            continue;
        }
        for (k, v) in CORNERS.iter().enumerate() {
            let mask = occ.entry(ids[e.first + v]).or_default();
            if *mask & (1 << k) != 0 {
                *mask |= 256;
            }
            *mask |= 1 << k;
        }
    }
    occ.into_iter()
        .filter_map(|(id, m)| {
            let directions = [0x0f, 0x33, 0x55]
                .iter()
                .filter(|&&b| m & b != 0 && m & !b != 0)
                .count();
            (m < 256 && m.count_ones() == 1 << directions).then_some(id)
        })
        .collect()
}

// The positive length ratio is forced by the first nonzero homogeneous
// component. The subsequent test covers every coefficient and component.
fn ratio(p: &[H], l: usize, r: usize, d: usize) -> Option<Q> {
    for i in (0..64).filter(|k| k / d % 4 == 0) {
        for k in 0..4 {
            let u = &p[l + i][k] - &p[l + i - d][k];
            if !u.is_zero() {
                let v = &p[r + i + d][k] - &p[r + i][k];
                if &u * &v <= Q::zero() {
                    return None;
                }
                return Some(&u / (&u + v));
            }
        }
    }
    None
}

fn smooth(p: &[H], l: usize, r: usize, t: &Q, stride: usize) -> (bool, bool) {
    let u = Q::one() - t;
    let mut two = true;
    for i in (0..64).filter(|k| k / stride % 4 == 0) {
        for k in 0..4 {
            let [a, b, c, d, e] = [
                l + i - 2 * stride,
                l + i - stride,
                l + i,
                r + i + stride,
                r + i + 2 * stride,
            ]
            .map(|j| &p[j][k]);
            if &u * b + t * d != *c {
                return (false, false);
            }
            two &= (b - &u * a) * &u == (d - t * e) * t;
        }
    }
    (true, two)
}

fn apply(p: &[H], r: &Row) -> H {
    if let [(i, w)] = r.as_slice() {
        if w.is_one() {
            return p[*i].clone();
        }
    }
    std::array::from_fn(|k| r.iter().map(|(i, w)| &p[*i][k] * w).sum())
}

pub(super) fn from_cells(
    cells: &[super::Cell],
    joins: &[super::Join],
    frame: &super::PocketFrame,
    budget: usize,
) -> Result<Mesh> {
    mesh::prepare(
        &mesh::Input {
            cells,
            joins,
            frame,
        },
        budget,
    )
}
