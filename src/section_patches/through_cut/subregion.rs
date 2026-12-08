//! The ring in an exact sub-box of the parent, for sections that are not
//! star-shaped from the hole centre.
//!
//! When the ring of the whole parent cannot be built (a side is not seen
//! in one monotone sweep from the centre, or a cell does not certify), the
//! parent is split along knot lines `u = u0, u1` and `v = v0, v1` into an
//! exact sub-box around the circle and the other cells of that grid (two
//! when the box spans the parent along one axis, at most eight), each an
//! exact restriction; the grid keeps every interface end to end. Every piece is the
//! parent's own map on its parameter box (knot insertion to full
//! multiplicity and an affine reparametrization to `[0, 1]`): no geometry
//! changes. The ring is built in the sub-box exactly as in the whole
//! parent, with the sub-box sides as prescribed outer sides. The split is
//! persistent because the hole requires it; it is reported (`restricted`).
//!
//! Candidate boxes are chosen from the floating preimage of the circle
//! (selection only); each candidate is proven exactly (clearance of every
//! sub-box side from the closed disk, an interior parameter of the sub-box
//! in the open disk, planar Jacobian of every new cell), so a wrong choice
//! can only refuse.

use super::super::jacobian::{circle_clearance, Clearance};
use super::ring::{self, RingPatch, Section};
use super::{f, ratio, ThroughCut};
use crate::constraint_system::Ratio;
use crate::exact::bezier::Q;
use crate::incidence::Orientation;
use crate::json::Json;
use crate::nurbs_body::geometry::stored;
use crate::nurbs_body::{DesignBoundaryRegion, NurbsBody};
use crate::nurbs_interface::{BoundaryRegion, VolumeInterface};
use crate::nurbs_volume::{rational, NurbsVolume};
use num_traits::{One, Zero};

type Result<T> = std::result::Result<T, &'static str>;

/// A parameter box `[lo, hi]` of the parent (`u`, `v`), full `w`.
#[derive(Clone, Debug, PartialEq)]
pub(super) struct ParamBox {
    pub(super) lo: [Q; 2],
    pub(super) hi: [Q; 2],
}

impl ParamBox {
    fn whole() -> Self {
        Self {
            lo: [Q::zero(), Q::zero()],
            hi: [Q::one(), Q::one()],
        }
    }

    fn is_whole(&self) -> bool {
        *self == Self::whole()
    }
}

/// Exact restriction of `parent` to a parameter box, renormalized to the
/// unit square (knots inserted to full multiplicity at the box lines).
pub(super) fn restrict(parent: &NurbsVolume, id: String, b: &ParamBox) -> Result<NurbsVolume> {
    let mut v = parent.clone();
    for axis in 0..2 {
        for t in [&b.lo[axis], &b.hi[axis]] {
            if t.is_zero() || t.is_one() {
                continue;
            }
            let r = stored(t)?;
            v = v
                .insert_knot(axis, r, v.degrees[axis])
                .map_err(|_| "through_cut_coefficients_exceed_storage")?;
        }
    }
    let mut ranges = [[0usize; 2]; 2];
    let mut knots: [Vec<Ratio>; 3] = [Vec::new(), Vec::new(), v.knots[2].clone()];
    for axis in 0..2 {
        let p = v.degrees[axis];
        let k: Vec<Q> = v.knots[axis].iter().map(|r| rational(*r)).collect();
        let (lo, hi) = (&b.lo[axis], &b.hi[axis]);
        let first = |t: &Q| k.iter().position(|x| x == t);
        let start = if lo.is_zero() {
            0
        } else {
            first(lo).ok_or("through_cut_restriction")? - 1
        };
        let end = if hi.is_one() {
            v.shape[axis] - 1
        } else {
            first(hi).ok_or("through_cut_restriction")? - 1
        };
        ranges[axis] = [start, end];
        let span = hi - lo;
        let mut local: Vec<Q> = vec![Q::zero(); p + 1];
        local.extend(
            k.iter()
                .filter(|x| *x > lo && *x < hi)
                .map(|x| (x - lo) / &span),
        );
        local.extend(vec![Q::one(); p + 1]);
        knots[axis] = local.iter().map(stored).collect::<Result<Vec<_>>>()?;
    }
    let [_, sv, sw] = v.shape;
    let mut controls = Vec::new();
    for i in ranges[0][0]..=ranges[0][1] {
        for j in ranges[1][0]..=ranges[1][1] {
            for l in 0..sw {
                controls.push(v.controls[(i * sv + j) * sw + l]);
            }
        }
    }
    let out = NurbsVolume {
        id,
        degrees: v.degrees,
        knots,
        shape: [
            ranges[0][1] - ranges[0][0] + 1,
            ranges[1][1] - ranges[1][0] + 1,
            sw,
        ],
        controls,
    };
    out.validate().map_err(|_| "through_cut_restriction")?;
    Ok(out)
}

/// Floating preimage of a point of the section (damped Newton from
/// `start`, selection only).
fn preimage(parent: &NurbsVolume, target: [f64; 2], start: [f64; 2]) -> Option<[f64; 2]> {
    let eval = |at: [f64; 2]| -> Option<([f64; 2], [[f64; 2]; 2])> {
        let q = at.map(|x| ratio(x.clamp(0.0, 1.0)));
        let e = parent.evaluate([q[0], q[1], Ratio::zero()]).ok()?;
        Some((
            [f(&e.point[0]) - target[0], f(&e.point[1]) - target[1]],
            [
                [f(&e.derivatives[0][0]), f(&e.derivatives[1][0])],
                [f(&e.derivatives[0][1]), f(&e.derivatives[1][1])],
            ],
        ))
    };
    let norm = |r: [f64; 2]| r[0].hypot(r[1]);
    let mut at = start;
    let (mut r, mut j) = eval(at)?;
    for _ in 0..60 {
        if norm(r) < 1e-9 {
            return Some(at);
        }
        let det = j[0][0] * j[1][1] - j[0][1] * j[1][0];
        if det == 0.0 || !det.is_finite() {
            return None;
        }
        let step = [
            (r[0] * j[1][1] - r[1] * j[0][1]) / det,
            (j[0][0] * r[1] - j[1][0] * r[0]) / det,
        ];
        let mut t = 1.0;
        loop {
            let cand = [
                (at[0] - t * step[0]).clamp(0.0, 1.0),
                (at[1] - t * step[1]).clamp(0.0, 1.0),
            ];
            if let Some((rc, jc)) = eval(cand) {
                if norm(rc) < norm(r) {
                    (at, r, j) = (cand, rc, jc);
                    break;
                }
            }
            t /= 2.0;
            if t < 1e-6 {
                return (norm(r) < 1e-7).then_some(at);
            }
        }
    }
    (norm(r) < 1e-7).then_some(at)
}

/// Number of circle points whose preimages bound the candidate boxes
/// (selection only).
const CIRCLE_SAMPLES: usize = 24;

/// Margins of the candidate boxes around the circle's preimage, in units
/// of its extent, largest first (selection only: every box is proven).
const MARGINS: [f64; 8] = [4.0, 2.0, 1.0, 0.5, 0.25, 0.125, 0.0625, 0.03125];

fn simplest(lo: f64, hi: f64) -> Q {
    let q = |v: f64| Q::from_float(v).expect("finite parameter");
    crate::exact::simplest_rational_between(&q(lo), &q(hi)).expect("nonempty interval")
}

/// Candidate sub-boxes, fewest pieces first (slabs along one axis, then
/// boxes), largest margin first within each kind.
pub(super) fn candidates(parent: &NurbsVolume, cut: &ThroughCut, start: [f64; 2]) -> Vec<ParamBox> {
    let (c, r) = ([f(&cut.centre[0]), f(&cut.centre[1])], f(&cut.radius));
    let mut lo = start;
    let mut hi = start;
    for k in 0..CIRCLE_SAMPLES {
        let a = std::f64::consts::TAU * k as f64 / CIRCLE_SAMPLES as f64;
        let Some(p) = preimage(parent, [c[0] + r * a.cos(), c[1] + r * a.sin()], start) else {
            return Vec::new();
        };
        for axis in 0..2 {
            lo[axis] = lo[axis].min(p[axis]);
            hi[axis] = hi[axis].max(p[axis]);
        }
    }
    let size = [hi[0] - lo[0], hi[1] - lo[1]];
    // An outward snapped interval [a, b] of the axis, or the whole axis.
    let interval = |axis: usize, m: f64| -> [Q; 2] {
        let pad = m * size[axis];
        let a = lo[axis] - pad;
        let b = hi[axis] + pad;
        let slack = 0.25 * pad.max(1e-6);
        let qa = if a - slack <= 0.0 {
            Q::zero()
        } else {
            simplest(a - slack, a)
        };
        let qb = if b + slack >= 1.0 {
            Q::one()
        } else {
            simplest(b, b + slack)
        };
        [qa, qb]
    };
    let mut out: Vec<ParamBox> = Vec::new();
    let mut push = |b: ParamBox| {
        if !b.is_whole() && !out.contains(&b) {
            out.push(b);
        }
    };
    for axis in 0..2 {
        for m in MARGINS {
            let [a, b] = interval(axis, m);
            let mut bx = ParamBox::whole();
            bx.lo[axis] = a;
            bx.hi[axis] = b;
            push(bx);
        }
    }
    for m in MARGINS {
        let [a0, b0] = interval(0, m);
        let [a1, b1] = interval(1, m);
        push(ParamBox {
            lo: [a0, a1],
            hi: [b0, b1],
        });
    }
    out
}

/// Exact containment of the closed disk in the image of a sub-box section
/// (every side piece strictly outside the disk; the interior point is
/// checked by the caller).
pub(super) fn contains(section: &Section, cut: &ThroughCut) -> Result<()> {
    for piece in section.boundary() {
        match circle_clearance(&piece, &cut.centre, &cut.radius) {
            Clearance::Outside => {}
            Clearance::Meets => return Err("through_cut_crosses_subregion_boundary"),
            Clearance::Inconclusive => return Err("through_cut_clearance_inconclusive"),
        }
    }
    Ok(())
}

/// A piece of the split parent: its parameter box and how it is built.
pub(super) struct Piece {
    pub(super) id: String,
    pub(super) rect: ParamBox,
    /// `Some(k)`: ring patch `k` of the sub-box (its outer side only lies on
    /// a box line); `None`: an exact restriction.
    pub(super) ring: Option<usize>,
}

/// The exact restrictions around a sub-box: the cells of the grid of the
/// box lines other than the box itself (row by row). The grid keeps every
/// interface end to end (no T-junction), so the boundary shell of the
/// body stays conforming along curved parameter lines.
pub(super) fn surrounding(b: &ParamBox) -> Vec<ParamBox> {
    let intervals = |axis: usize| -> Vec<[Q; 2]> {
        let cuts = [Q::zero(), b.lo[axis].clone(), b.hi[axis].clone(), Q::one()];
        cuts.windows(2)
            .filter(|w| w[0] < w[1])
            .map(|w| [w[0].clone(), w[1].clone()])
            .collect()
    };
    let mut out = Vec::new();
    for v in intervals(1) {
        for u in intervals(0) {
            let cell = ParamBox {
                lo: [u[0].clone(), v[0].clone()],
                hi: [u[1].clone(), v[1].clone()],
            };
            if cell != *b {
                out.push(cell);
            }
        }
    }
    out
}

/// A boundary segment of a piece on a parameter line of the parent: the
/// line (`axis` 0: `u = c`, 1: `v = c`), its interval along the line, and
/// the piece side carrying it (parameter increasing with the parent's).
struct Segment {
    piece: usize,
    axis: usize,
    c: Q,
    range: [Q; 2],
    side: (usize, bool),
}

fn segments(pieces: &[Piece]) -> Vec<Segment> {
    let mut out = Vec::new();
    for (n, p) in pieces.iter().enumerate() {
        let r = &p.rect;
        let all = [
            (
                0,
                r.lo[0].clone(),
                [r.lo[1].clone(), r.hi[1].clone()],
                (0, false),
            ),
            (
                0,
                r.hi[0].clone(),
                [r.lo[1].clone(), r.hi[1].clone()],
                (0, true),
            ),
            (
                1,
                r.lo[1].clone(),
                [r.lo[0].clone(), r.hi[0].clone()],
                (1, false),
            ),
            (
                1,
                r.hi[1].clone(),
                [r.lo[0].clone(), r.hi[0].clone()],
                (1, true),
            ),
        ];
        // Ring patch k owns only its outer side, on box side k.
        let keep = |side: (usize, bool)| match p.ring {
            None => true,
            Some(k) => super::side_of_pair(side) == k,
        };
        for (axis, c, range, side) in all {
            if keep(side) {
                out.push(Segment {
                    piece: n,
                    axis,
                    c,
                    range,
                    side,
                });
            }
        }
    }
    out
}

fn overlap(a: &[Q; 2], b: &[Q; 2]) -> Option<[Q; 2]> {
    let lo = if a[0] > b[0] { &a[0] } else { &b[0] };
    let hi = if a[1] < b[1] { &a[1] } else { &b[1] };
    (lo < hi).then(|| [lo.clone(), hi.clone()])
}

fn local(x: &Q, range: &[Q; 2]) -> Q {
    (x - &range[0]) / (&range[1] - &range[0])
}

fn ratios(a: &Q, b: &Q) -> Result<[Ratio; 2]> {
    Ok([stored(a)?, stored(b)?])
}

/// Interfaces of the split parent: its own interfaces cut along the pieces
/// on each side (the neighbour's domain narrowed by the same affine map,
/// reversed when the interface flips the side parameter), interfaces
/// between neighbouring pieces, and the ring's corner lines.
pub(super) fn interfaces(
    body: &NurbsBody,
    replaced: &str,
    pieces: &[Piece],
    ring_ids: &[String],
) -> Result<Vec<VolumeInterface>> {
    let segs = segments(pieces);
    let mut out = Vec::new();
    for i in &body.interfaces {
        let (mine, other, first) = if i.first.parent_id == replaced {
            (&i.first, &i.second, true)
        } else if i.second.parent_id == replaced {
            (&i.second, &i.first, false)
        } else {
            out.push(i.clone());
            continue;
        };
        if i.orientation.swap || mine.axis == 2 {
            return Err("through_cut_interface_layout");
        }
        let flip = i.orientation.flip_first;
        let c = if mine.upper { Q::one() } else { Q::zero() };
        let d = mine.domain[0].map(rational);
        let e = other.domain[0].map(rational);
        for s in segs.iter().filter(|s| s.axis == mine.axis && s.c == c) {
            let Some([y0, y1]) = overlap(&d, &s.range) else {
                continue;
            };
            let (s0, s1) = (local(&y0, &d), local(&y1, &d));
            let at = |t: &Q| &e[0] + t * (&e[1] - &e[0]);
            let narrowed = if flip {
                [at(&(Q::one() - &s1)), at(&(Q::one() - &s0))]
            } else {
                [at(&s0), at(&s1)]
            };
            let mut m = BoundaryRegion {
                parent_id: pieces[s.piece].id.clone(),
                axis: s.side.0,
                upper: s.side.1,
                domain: [
                    ratios(&local(&y0, &s.range), &local(&y1, &s.range))?,
                    mine.domain[1],
                ],
            };
            let mut o = other.clone();
            o.domain[0] = ratios(&narrowed[0], &narrowed[1])?;
            let (first_r, second_r) = if first { (m, o) } else { (o, m) };
            out.push(VolumeInterface {
                first: first_r,
                second: second_r,
                orientation: i.orientation.clone(),
            });
        }
    }
    // Between pieces: segments on the same interior line.
    for (a, sa) in segs.iter().enumerate() {
        for sb in segs.iter().skip(a + 1) {
            if sa.piece == sb.piece || sa.axis != sb.axis || sa.c != sb.c {
                continue;
            }
            if sa.c.is_zero() || sa.c.is_one() {
                continue;
            }
            let Some([y0, y1]) = overlap(&sa.range, &sb.range) else {
                continue;
            };
            let region = |s: &Segment| -> Result<BoundaryRegion> {
                Ok(BoundaryRegion {
                    parent_id: pieces[s.piece].id.clone(),
                    axis: s.side.0,
                    upper: s.side.1,
                    domain: [
                        ratios(&local(&y0, &s.range), &local(&y1, &s.range))?,
                        super::unit(),
                    ],
                })
            };
            out.push(VolumeInterface {
                first: region(sa)?,
                second: region(sb)?,
                orientation: Orientation {
                    swap: false,
                    flip_first: false,
                    flip_second: false,
                },
            });
        }
    }
    out.extend(super::corner_lines(ring_ids));
    Ok(out)
}

/// Narrow a source-domain record (`oriented_subinterval`) to the part
/// `[s0, s1]` (fractions of the region's own domain).
fn narrow_metadata(metadata: &Json, s0: &Q, s1: &Q) -> Result<Json> {
    let Ok(source) = metadata.field("source_domain") else {
        return Ok(metadata.clone());
    };
    let interval = source
        .field("oriented_subinterval")
        .and_then(Json::items)
        .map_err(|_| "through_cut_region_metadata")?;
    let value = |j: &Json| -> Result<Q> {
        let n: i128 = j
            .field("numerator")
            .and_then(|v| v.number())
            .map_err(|_| "through_cut_region_metadata")?;
        let d: i128 = j
            .field("denominator")
            .and_then(|v| v.number())
            .map_err(|_| "through_cut_region_metadata")?;
        Ok(Q::new(n.into(), d.into()))
    };
    let [a, b] = [value(&interval[0])?, value(&interval[1])?];
    let at = |t: &Q| &a + t * (&b - &a);
    let json = |q: &Q| -> Result<Json> {
        let r = stored(q)?;
        Ok(crate::json::object([
            ("denominator", Json::Number(r.denominator().to_string())),
            ("numerator", Json::Number(r.numerator().to_string())),
        ]))
    };
    let mut out = metadata.clone();
    let mut src = source.clone();
    if let Json::Object(fields) = &mut src {
        fields.insert(
            "oriented_subinterval".into(),
            Json::Array(vec![json(&at(s0))?, json(&at(s1))?]),
        );
    }
    if let Json::Object(fields) = &mut out {
        fields.insert("source_domain".into(), src);
    }
    Ok(out)
}

/// Regions of the split parent: side regions cut along the pieces (source
/// domains narrowed), cap regions copied to every piece, other parents'
/// regions unchanged. The hole wall is added by the caller.
pub(super) fn regions(
    body: &NurbsBody,
    replaced: &str,
    pieces: &[Piece],
) -> Result<Vec<DesignBoundaryRegion>> {
    let segs = segments(pieces);
    let mut out = Vec::new();
    for region in &body.boundary_regions {
        let r = &region.region;
        if r.parent_id != replaced {
            out.push(region.clone());
            continue;
        }
        if r.axis == 2 {
            if r.domain != [super::unit(), super::unit()] {
                return Err("through_cut_split_cap_region");
            }
            for p in pieces {
                let mut copy = region.clone();
                copy.region.parent_id = p.id.clone();
                out.push(copy);
            }
            continue;
        }
        let c = if r.upper { Q::one() } else { Q::zero() };
        let d = r.domain[0].map(rational);
        for s in segs.iter().filter(|s| s.axis == r.axis && s.c == c) {
            let Some([y0, y1]) = overlap(&d, &s.range) else {
                continue;
            };
            let mut copy = region.clone();
            copy.region.parent_id = pieces[s.piece].id.clone();
            copy.region.axis = s.side.0;
            copy.region.upper = s.side.1;
            copy.region.domain[0] = ratios(&local(&y0, &s.range), &local(&y1, &s.range))?;
            copy.metadata = narrow_metadata(&region.metadata, &local(&y0, &d), &local(&y1, &d))?;
            out.push(copy);
        }
    }
    Ok(out)
}

/// The ring of a sub-box: its section, clearance and ring patches.
pub(super) fn ring_in(sub: &NurbsVolume, cut: &ThroughCut) -> Result<(Vec<RingPatch>, Vec<Q>)> {
    let breaks = super::super::native_cap::untreated_breaks(sub)
        .map_err(|_| "through_cut_parent_not_plain")?;
    let (section, heights) = super::section(sub, breaks)?;
    contains(&section, cut)?;
    Ok((ring::ring(&section, &cut.centre, &cut.radius)?, heights))
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A restriction evaluates exactly like the parent at the mapped
    /// parameters (knot insertion and affine renormalization only).
    #[test]
    fn restrictions_are_exact() {
        let recipe = crate::section_patches::section_recipe_from_spans(
            &[
                vec![[0.0, 0.0, 1.0], [30.0, 0.0, 1.0]],
                vec![[30.0, 0.0, 1.0], [30.0, 20.0, 1.0]],
                vec![[30.0, 20.0, 1.0], [0.0, 20.0, 1.0]],
                vec![[0.0, 20.0, 1.0], [0.0, 0.0, 1.0]],
                vec![
                    [10.0, 6.0, 1.0],
                    [12.0, 14.0, 1.0],
                    [18.0, 14.0, 1.0],
                    [20.0, 6.0, 1.0],
                ],
                vec![[20.0, 6.0, 1.0], [10.0, 6.0, 1.0]],
            ],
            &["a", "b", "c", "d", "s", "e"].map(String::from),
            8.0,
            "sk",
        )
        .unwrap();
        let body = crate::section_patches::native_body(&recipe).unwrap();
        let q = |n: i64, d: i64| Q::new(n.into(), d.into());
        let b = ParamBox {
            lo: [q(1, 4), q(1, 3)],
            hi: [q(5, 8), q(7, 9)],
        };
        for parent in &body.parents {
            let sub = restrict(parent, "sub".into(), &b).unwrap();
            for (s, t, w) in [(0, 0, 0), (1, 3, 1), (2, 1, 0), (3, 3, 1), (1, 2, 1)] {
                let l = |k: i64| q(k, 3);
                let (ls, lt, lw) = (l(s), l(t), l(w));
                let gu = &b.lo[0] + &ls * (&b.hi[0] - &b.lo[0]);
                let gv = &b.lo[1] + &lt * (&b.hi[1] - &b.lo[1]);
                let r = |x: &Q| stored(x).unwrap();
                let a = sub.evaluate([r(&ls), r(&lt), r(&lw)]).unwrap().point;
                let e = parent.evaluate([r(&gu), r(&gv), r(&lw)]).unwrap().point;
                assert_eq!(a, e, "{}", parent.id);
            }
        }
    }
}
