//! One exact bisection of the bridge sheet if the element budget permits.
//! A prism is split along a ray from its apex. The rows have degrees
//! 0,1,2,3 in the angular coordinate, with the opposite order at a right tip.
use super::*;

#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub enum Layout {
    Compatible,
    Compact,
    Midpoint,
}

/// The first entries are in original closure order, including closure cuts.
/// Each extra face is a fragment of an input face or a new internal knot.
pub struct GlobalNet {
    pub spline: Spline,
    pub layout: Layout,
    pub element_sources: Vec<usize>,
    pub face_sources: Vec<Option<usize>>,
    pub original_orders: Vec<usize>,
}

pub(super) struct Partition {
    elements: Vec<usize>,
    faces: Vec<Option<usize>>,
    n: usize,
}

impl Partition {
    pub(super) fn original(m: &Mesh) -> Self {
        Self {
            elements: (0..m.elements.len()).collect(),
            faces: (0..m.faces.len()).map(Some).collect(),
            n: m.faces.len(),
        }
    }

    pub(super) fn result(self, spline: Spline, layout: Layout) -> GlobalNet {
        let mut orders = vec![2; self.n];
        for (f, source) in spline.faces.iter().zip(&self.faces) {
            if let Some(i) = source {
                orders[*i] = orders[*i].min(f.order);
            }
        }
        GlobalNet {
            spline,
            layout,
            element_sources: self.elements,
            face_sources: self.faces,
            original_orders: orders,
        }
    }

    pub(super) fn bisect(&mut self, m: &mut Mesh, selected: &[bool]) -> Result<()> {
        let mut upper: Vec<_> = (0..m.elements.len()).collect();
        let mut extra = vec![];
        for (i, &yes) in selected.iter().enumerate() {
            if !yes {
                continue;
            }
            upper[i] = m.elements.len();
            self.elements.push(i);
            split(m, i);
            extra.push(Face::new(i, upper[i], 1));
            self.faces.push(None);
        }
        for (k, f) in m.faces.iter_mut().enumerate() {
            let [a, b] = f.pair;
            if f.axis == 1 {
                f.pair[0] = upper[a];
            } else if selected[a] != selected[b] {
                return Err("line_open_sheet");
            } else if selected[a] {
                extra.push(Face::new(upper[a], upper[b], f.axis));
                self.faces.push(Some(k));
            }
        }
        m.faces.extend(extra);
        Ok(())
    }
}

fn split(m: &mut Mesh, i: usize) {
    let el = &mut m.elements[i];
    let mut upper = el.clone();
    upper.first = m.points.len();
    let half = Q::new(1.into(), 2.into());
    let mid = (&el.window[0][0] + &el.window[0][1]) * &half;
    el.window[0][1] = mid.clone();
    upper.window[0][0] = mid;
    m.points.extend_from_within(el.first..el.first + el.len());
    let mut offset = 0usize;
    for k in 0..4 {
        let n = if el.kind == Kind::Hex { 4 } else { k + 1 };
        for depth in 0..4 {
            let index = |j: usize| offset + 4 * j + depth;
            let controls: Vec<_> = (0..n)
                .map(|j| m.points[el.first + index(j)].clone())
                .collect();
            let (mut lo, mut hi) = bezier::split(&controls, &half);
            if el.kind == (Kind::Prism { right: true }) {
                std::mem::swap(&mut lo, &mut hi);
            }
            for (j, (a, b)) in lo.into_iter().zip(hi).enumerate() {
                m.points[el.first + index(j)] = a;
                m.points[upper.first + index(j)] = b;
            }
        }
        offset += 4 * n;
    }
    m.elements.push(upper);
}

impl GlobalNet {
    pub fn counts(&self) -> [usize; 3] {
        let mut out = [0; 3];
        for (f, &order) in self.spline.faces.iter().zip(&self.original_orders) {
            let [a, b] = f.pair.map(|i| self.spline.elements[i].parent);
            if a != b {
                out[order] += 1;
            }
        }
        out
    }

    pub(super) fn prefer(&self, other: &Self, limit: usize) -> bool {
        let [z, _, two] = self.counts();
        let [oz, _, otwo] = other.counts();
        let preserves = other
            .original_orders
            .iter()
            .zip(&self.original_orders)
            .enumerate()
            .all(|(i, (old, new))| {
                let [a, b] = self.spline.faces[i]
                    .pair
                    .map(|k| self.spline.elements[k].parent);
                a == b || new >= old
            });
        preserves
            && z <= oz
            && two >= otwo
            && self.spline.controls.len() <= limit
            && (z < oz || two > otwo)
            && supports(&self.spline)
                .iter()
                .all(|v| v.len() <= 4usize.pow(3))
    }
}
