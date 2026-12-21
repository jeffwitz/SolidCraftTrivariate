//! Lower envelope of travel times to the downstream box planes. Every
//! comparison is affine on the entry plane. No point samples or face IDs.
use super::{q, Exit, Result, Q};
use crate::exact::planar::Point;
use num_traits::{Signed, Zero};

#[derive(Clone, Copy, PartialEq, Eq)]
pub(super) struct Active(pub [bool; 3]);

impl Active {
    pub fn exit(self) -> Exit {
        match self.0 {
            [true, true, true] => Exit::AcrossVertex,
            [false, false, true] => Exit::Opposite,
            [true, false, false] | [false, true, false] => Exit::Side,
            [false, false, false] => unreachable!("empty first-hit diagram"),
            _ => Exit::AcrossEdge,
        }
    }

    pub fn pair(self) -> Option<[usize; 2]> {
        let omitted = self.0.iter().position(|&x| !x)?;
        let pair = [(omitted + 1) % 3, (omitted + 2) % 3];
        pair.iter().all(|&i| self.0[i]).then_some(pair)
    }
}

/// The same two-plane envelope for a strip and for a spatial chord.
/// Zero at an extremum is contact, not a cut through the material.
pub(super) fn pair([a, b]: [usize; 2], min: Q, max: Q) -> Result<Active> {
    if max.is_zero() || min.is_zero() {
        return Err("non-transverse box edge contact");
    }
    let mut hits = [false; 3];
    hits[a] = min.is_negative();
    hits[b] = max.is_positive();
    Ok(Active(hits))
}

pub(super) struct Diagram {
    pub v: Point,
    pub vertex: Point,
    height: Q,
}
impl Diagram {
    pub fn new(size: &[Q; 3], v: Point) -> Self {
        let vertex = std::array::from_fn(|i| {
            let end = if v[i].is_positive() {
                size[i].clone()
            } else {
                q(0)
            };
            end - &v[i] * &size[2]
        });
        Self {
            v,
            vertex,
            height: size[2].clone(),
        }
    }
    pub fn depth(&self, p: &Point) -> [Q; 3] {
        [
            &self.height + (&self.vertex[0] - &p[0]) / &self.v[0],
            &self.height + (&self.vertex[1] - &p[1]) / &self.v[1],
            self.height.clone(),
        ]
    }

    /// If one fixed convex combination of two arrival times precedes the
    /// third on every control, the third cannot win anywhere in the hull.
    /// Intersect the open linear constraints on its mixing coefficient.
    pub fn classify(&self, hull: &[Point]) -> Result<Active> {
        let times: Vec<_> = hull.iter().map(|p| self.depth(p)).collect();
        for k in 0..3 {
            let (i, j) = ((k + 1) % 3, (k + 2) % 3);
            let (mut lo, mut hi) = (q(0), q(1));
            let mut range = vec![];
            for t in &times {
                let a = &t[i] - &t[j];
                let b = &t[k] - &t[j];
                if a.is_positive() {
                    hi = hi.min(&b / &a);
                } else if a.is_negative() {
                    lo = lo.max(&b / &a);
                } else if !b.is_positive() {
                    hi = q(0);
                }
                range.push(a);
                if lo >= hi {
                    break;
                }
            }
            if lo < hi {
                let low = range.iter().min().ok_or("empty arrival diagram")?;
                return pair([i, j], low.clone(), range.iter().max().unwrap().clone());
            }
        }
        // Not a proof that all three faces occur! The polar test and
        // incidence checks must still certify the actual active regions.
        Ok(Active([true; 3]))
    }

    /// Direction of the equal-time line of two faces. All three lines
    /// pass through the projected corner, even if it is outside the box.
    fn tangent(&self, [i, j]: [usize; 2]) -> Point {
        match (i, j) {
            (0, 1) => self.v.clone(),
            (1, 2) => [-&self.v[0], q(0)],
            (2, 0) => [q(0), -&self.v[1]],
            _ => unreachable!(),
        }
    }
    pub fn rays(&self, hits: Active) -> Vec<Point> {
        if hits.0 == [true; 3] {
            return [[0, 1], [1, 2], [2, 0]].map(|a| self.tangent(a)).into();
        }
        if let Some(pair) = hits.pair() {
            let d = self.tangent(pair);
            return vec![d.clone(), d.map(|x| -x)];
        }
        vec![]
    }
    pub fn center(&self, hits: Active, bounds: &[[Q; 2]; 2]) -> Point {
        if hits.0 == [true; 3] {
            return self.vertex.clone();
        }
        let m: Point = bounds.each_ref().map(|[a, b]| (a + b) / q(2));
        let Some(pair) = hits.pair() else { return m };
        let d = self.tangent(pair);
        use crate::exact::planar::{dot, sub};
        let t = dot(&sub(&m, &self.vertex), &d) / dot(&d, &d);
        std::array::from_fn(|i| &self.vertex[i] + &t * &d[i])
    }
}
