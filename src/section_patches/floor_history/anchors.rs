//! SolidCraft retains the original pick, tangent and body bounds after
//! editing a dimension. Transport only a proven intrinsic coordinate on
//! the *same* named edge. All normal selection checks still follow.
use super::{context::plane, layers::feature, point, Pick};
use crate::{
    exact::{
        frame::{difference, Point3},
        polynomial::rational_sqrt,
        vector::dot3_q,
    },
    json::Json,
    section_patches::solidcraft_columns::raw_literal,
};
use num_traits::{One, Signed, Zero};

#[derive(PartialEq)]
struct Capture {
    low: Point3,
    high: Point3,
    tangent: Point3,
}
impl Capture {
    fn read(value: &Json, p: &Point3) -> Option<Self> {
        let v = Self {
            low: point(value.field("min").ok()?).ok()?,
            high: point(value.field("max").ok()?).ok()?,
            tangent: point(value.field("dir").ok()?).ok()?,
        };
        (0..3)
            .all(|i| v.low[i] < v.high[i] && v.low[i] <= p[i] && p[i] <= v.high[i])
            .then_some(v)
    }
}

struct Anchor<'a> {
    at: &'a Point3,
    pick: &'a Pick,
    capture: Capture,
}

impl Anchor<'_> {
    // When the tool lies inside the stock, the stock bounds do not
    // identify the old tool extent. Require another distinct incident
    // rail that independently records the same support coordinate.
    fn known_extent(&self, face: &(String, String), k: usize, others: &[Option<Self>]) -> bool {
        others.iter().flatten().any(|other| {
            other.capture.low == self.capture.low
                && other.capture.high == self.capture.high
                && other.pick.owners == self.pick.owners
                && other.at[k] == self.at[k]
                && other.pick.faces.contains(face)
                && other
                    .pick
                    .faces
                    .iter()
                    .any(|f| !self.pick.faces.contains(f))
        })
    }

    fn planes(&self, owner: &Json, all: &[Option<Self>]) -> Option<Point3> {
        let base = point(owner.field("corner").ok()?).ok()?;
        let root = owner.field("operation").ok()?.text().ok()? == "new_body";
        let dimension =
            |i: usize| raw_literal(owner.field(["length", "width", "height"][i]).ok()?).ok();
        let mut next = self.at.clone();
        let mut axes = [false; 3];
        let c = &self.capture;
        for face in &self.pick.faces {
            let (k, high) = plane(&face.1)?;
            if axes[k] || !c.tangent[k].is_zero() {
                return None;
            }
            axes[k] = true;
            if !high {
                if self.at[k] != base[k] {
                    return None;
                }
                continue;
            }
            let now = &base[k] + dimension(k)?;
            if now == self.at[k] {
                continue;
            }
            let from_root = root && c.low[k] == base[k] && self.at[k] == c.high[k];
            if self.at[k] <= base[k] || !(from_root || self.known_extent(face, k, all)) {
                return None;
            }
            next[k] = now;
        }
        let k = axes.iter().position(|b| !b)?;
        if !c.tangent[k].abs().is_one() || self.at[k] <= base[k] {
            return None;
        }
        let length = dimension(k)?;
        // Leave an interior witness fixed. Transport through the old
        // normalised station only if the shortened edge lost that point.
        if self.at[k] >= &base[k] + &length {
            if !root || c.low[k] != base[k] || self.at[k] >= c.high[k] {
                return None;
            }
            next[k] = &base[k] + (&self.at[k] - &base[k]) * length / (&c.high[k] - &c.low[k]);
        }
        Some(next)
    }

    fn circle(&self, owner: &Json) -> Option<Point3> {
        // A complete circle has no single chord direction. Preserve its
        // spoke, using the fixed centre of the named generator. Never
        // reinterpret a point on the wrong cap as a change of radius.
        let c = &self.capture;
        if !c.tangent.iter().all(Zero::is_zero) {
            return None;
        }
        let [a, b] = self.pick.faces.as_slice() else {
            return None;
        };
        let top = match (a.1.as_str(), b.1.as_str()) {
            ("side", "bottom") | ("bottom", "side") => false,
            ("side", "top") | ("top", "side") => true,
            _ => return None,
        };
        let axis = point(owner.field("axis").ok()?).ok()?;
        let k = axis.iter().position(|v| v.abs().is_one())?;
        if axis.iter().filter(|v| !v.is_zero()).count() != 1 {
            return None;
        }
        let mut center = point(owner.field("base").ok()?).ok()?;
        if top {
            center[k] += &axis[k] * raw_literal(owner.field("height").ok()?).ok()?;
        }
        if self.at[k] != center[k] {
            return None;
        }
        let spoke = difference(self.at, &center);
        let old = rational_sqrt(&dot3_q(&spoke, &spoke))?;
        let new = raw_literal(owner.field("radius").ok()?).ok()?;
        if !old.is_positive()
            || !new.is_positive()
            || (0..3)
                .any(|i| i != k && (&center[i] - &old < c.low[i] || &center[i] + &old > c.high[i]))
        {
            return None;
        }
        Some(std::array::from_fn(|i| {
            &center[i] + &spoke[i] * &new / &old
        }))
    }

    fn transfer(&self, history: &Json, all: &[Option<Self>]) -> Option<Point3> {
        if self.pick.owners.len() != 1 {
            return None;
        }
        let owner = feature(history, self.pick.owners.first()?).ok()?;
        match owner.field("type").ok()?.text().ok()? {
            "box" => self.planes(owner, all),
            "cylinder" => self.circle(owner),
            _ => None,
        }
    }
}

/// A missing or ambiguous capture grants no authority to move the pick.
/// Preserve the original point in that case, for the ordinary strict check.
pub(super) fn restore(history: &Json, op: &Json, names: &[Json], picks: &mut [Pick]) {
    let Ok(refs) = op.field("edge_refs").and_then(Json::items) else {
        return;
    };
    if picks.len() != refs.len() {
        return;
    }
    let anchors: Vec<_> = picks
        .iter()
        .zip(names)
        .zip(refs)
        .map(|((pick, name), r)| {
            if name.text().ok()?.contains('#') {
                return None;
            }
            let at = pick.at.as_ref()?;
            let capture = Capture::read(r, at)?;
            Some(Anchor { at, pick, capture })
        })
        .collect();
    let points: Vec<_> = anchors
        .iter()
        .map(|a| a.as_ref()?.transfer(history, &anchors))
        .collect();
    for (p, next) in picks.iter_mut().zip(points) {
        if next.is_some() {
            p.at = next;
        }
    }
}
