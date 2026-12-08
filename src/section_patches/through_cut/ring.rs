//! The ring of a through hole inside one plain parent: four ruled patches
//! between the parent's own sides (unchanged) and the exact circle.
//!
//! Patch `k` keeps the parameter orientation of the replaced parent: side
//! `k` of the parent (0: `v = 0`, 1: `u = 1`, 2: `v = 1`, 3: `u = 0`) is its
//! outer side at the same place, with the same parameter, controls and
//! weights (exact refinement or elevation only); the other parameter is
//! radial, degree 1, towards the circle. The circle is split at rational
//! points facing the parent's corners; every arc piece is the standard
//! rational quadratic `(1, cos(a/2), 1)` of a circle with rational centre
//! and radius, whose half-angle has rational sine and cosine (points of
//! doubled rational angles), so all arc joints and corner lines have weight
//! 1 and neighbouring patches share their corner lines exactly.

use super::super::geometry::H;
use super::super::jacobian;
use crate::exact::bezier::{elevate, Q};
use num_traits::{One, Signed, Zero};

type Result<T> = std::result::Result<T, &'static str>;

/// The planar section of a plain parent: `u`-major homogeneous net of
/// degrees `[pu, pv]` with C0 joints at `breaks`.
pub(super) struct Section {
    pub(super) degrees: [usize; 2],
    pub(super) breaks: [Vec<Q>; 2],
    pub(super) shape: [usize; 2],
    pub(super) net: Vec<H>,
}

impl Section {
    fn at(&self, i: usize, j: usize) -> &H {
        &self.net[i * self.shape[1] + j]
    }

    /// Bézier pieces of side `k`, along its increasing parameter.
    fn side(&self, k: usize) -> Vec<Vec<H>> {
        let along = along_axis(k);
        let p = self.degrees[along];
        let spans = self.breaks[along].len() - 1;
        let [su, sv] = self.shape;
        (0..spans)
            .map(|s| {
                (s * p..=(s + 1) * p)
                    .map(|m| match k {
                        0 => self.at(m, 0).clone(),
                        1 => self.at(su - 1, m).clone(),
                        2 => self.at(m, sv - 1).clone(),
                        _ => self.at(0, m).clone(),
                    })
                    .collect()
            })
            .collect()
    }

    /// Homogeneous corners `(u, v)` = (0,0), (1,0), (1,1), (0,1).
    fn corners(&self) -> [H; 4] {
        let [su, sv] = self.shape;
        [
            self.at(0, 0).clone(),
            self.at(su - 1, 0).clone(),
            self.at(su - 1, sv - 1).clone(),
            self.at(0, sv - 1).clone(),
        ]
    }

    /// Every side piece, for the clearance proof.
    pub(super) fn boundary(&self) -> Vec<Vec<H>> {
        (0..4).flat_map(|k| self.side(k)).collect()
    }
}

/// Parameter axis running along side `k`.
pub(super) fn along_axis(k: usize) -> usize {
    if k % 2 == 0 {
        0
    } else {
        1
    }
}

/// The outer side lies at radial parameter 1 (sides `u = 1`, `v = 1`).
pub(super) fn outer_at_one(k: usize) -> bool {
    k == 1 || k == 2
}

/// One ring patch: degrees `[pu, pv]`, C0 breaks, `u`-major full net.
pub(super) struct RingPatch {
    pub(super) degrees: [usize; 2],
    pub(super) breaks: [Vec<Q>; 2],
    pub(super) shape: [usize; 2],
    pub(super) net: Vec<H>,
    pub(super) cells: usize,
}

/// A unit vector with rational coordinates, the half of a circle angle.
type Half = [Q; 2];

/// A rational half-angle vector of a circle point whose direction lies in
/// `[lo, hi]` (radians, an interval of less than a half turn around
/// `phi`): the simplest rational quarter-angle tangent in that interval, so
/// the stored integer controls stay small. Intervals of different split
/// points are disjoint, which keeps the split points in order (selection
/// only: any point gives an exact circle).
fn half_vector(phi: f64, lo: f64, hi: f64) -> Half {
    let tau = std::f64::consts::TAU;
    // Reduce phi to (-pi, pi] and keep the interval on the same branch.
    let shift = ((phi + std::f64::consts::PI) / tau).ceil() * tau - tau;
    let [lo, hi] = [
        (lo - shift).max(-std::f64::consts::PI + 1e-9),
        (hi - shift).min(std::f64::consts::PI),
    ];
    let q = |v: f64| Q::from_float((v / 4.0).tan()).expect("finite angle");
    let t = crate::exact::simplest_rational_between(&q(lo), &q(hi))
        .expect("an interval of positive width");
    let d = Q::one() + &t * &t;
    [
        (Q::one() - &t * &t) / &d,
        (Q::from_integer(2.into()) * &t) / d,
    ]
}

/// Share of the angular gap to a neighbouring split point that a split
/// point may move (below one half keeps the intervals disjoint).
const SPLIT_SHARE: f64 = 1.0 / 3.0;

fn split_half(phi: f64, gaps: [f64; 2]) -> Half {
    half_vector(
        phi,
        phi - gaps[0] * SPLIT_SHARE,
        phi + gaps[1] * SPLIT_SHARE,
    )
}

fn on_circle(centre: &[Q; 2], radius: &Q, h: &Half) -> H {
    let (c, s) = (&h[0], &h[1]);
    [
        &centre[0] + radius * (c * c - s * s),
        &centre[1] + radius * Q::from_integer(2.into()) * s * c,
        Q::one(),
    ]
}

/// The counterclockwise arc piece between two circle points given by their
/// half-angle vectors (the half-angle difference below `pi / 2`).
fn arc_piece(centre: &[Q; 2], radius: &Q, a: &Half, b: &Half) -> Result<Vec<H>> {
    let mut b = b.clone();
    let mut cd = &a[0] * &b[0] + &a[1] * &b[1];
    if cd.is_negative() {
        b = [-b[0].clone(), -b[1].clone()];
        cd = -cd;
    }
    // Counterclockwise and short: sin of the half-angle difference > 0.
    let sd = &a[0] * &b[1] - &a[1] * &b[0];
    if !cd.is_positive() || !sd.is_positive() {
        return Err("through_cut_arc_split");
    }
    let cm = &a[0] * &b[0] - &a[1] * &b[1];
    let sm = &a[1] * &b[0] + &a[0] * &b[1];
    let middle = [
        &centre[0] * &cd + radius * cm,
        &centre[1] * &cd + radius * sm,
        cd,
    ];
    Ok(vec![
        on_circle(centre, radius, a),
        middle,
        on_circle(centre, radius, &b),
    ])
}

fn scaled(piece: Vec<H>, k: &Q) -> Vec<H> {
    piece.into_iter().map(|h| h.map(|v| v * k)).collect()
}

fn angle(centre: &[Q; 2], h: &H) -> f64 {
    let f = |q: &Q| super::super::geometry::float(q);
    let (x, y) = (f(&(&h[0] / &h[2])), f(&(&h[1] / &h[2])));
    (y - f(&centre[1])).atan2(x - f(&centre[0]))
}

/// `raw` shifted by whole turns next to `near`.
fn unwrap_near(raw: f64, near: f64) -> f64 {
    let tau = std::f64::consts::TAU;
    raw + ((near - raw) / tau).round() * tau
}

/// Largest angle covered by one arc piece (selection only; any piece below
/// a half turn is exact).
const MAX_PIECE_ANGLE: f64 = 2.0 * std::f64::consts::FRAC_PI_3;

/// A side of the parent in its parameter order, split so that each span
/// faces an arc piece below `MAX_PIECE_ANGLE`: pieces, breaks and the
/// direction angles of its joints (monotone from one corner to the other).
#[derive(Clone)]
struct Layout {
    outer: Vec<Vec<H>>,
    breaks: Vec<Q>,
    angles: Vec<f64>,
    ends: [f64; 2],
}

fn joint_angles(outer: &[Vec<H>], centre: &[Q; 2], ends: [f64; 2]) -> Result<Vec<f64>> {
    let [pa, pb] = ends;
    let sign = (pb - pa).signum();
    let mut out = vec![pa];
    for (s, piece) in outer.iter().enumerate().skip(1) {
        // Unwrapped next to the previous joint (consecutive joints are
        // close; a large sweep may be very uneven along the side).
        let a = unwrap_near(angle(centre, &piece[0]), out[s - 1]);
        if (a - out[s - 1]) * sign <= 0.0 || (pb - a) * sign <= 0.0 {
            return Err("through_cut_side_not_visible");
        }
        out.push(a);
    }
    out.push(pb);
    Ok(out)
}

impl Layout {
    /// Exact halving of span `s` of the side (its arc piece is split at
    /// the direction of the new joint).
    fn halve(&mut self, s: usize, centre: &[Q; 2]) -> Result<()> {
        let half = Q::new(1.into(), 2.into());
        let (l, r) = crate::exact::bezier::split(&self.outer[s], &half);
        self.outer.splice(s..=s, [l, r]);
        let middle = (&self.breaks[s] + &self.breaks[s + 1]) * &half;
        self.breaks.insert(s + 1, middle);
        self.angles = joint_angles(&self.outer, centre, self.ends)?;
        Ok(())
    }
}

fn layout(section: &Section, k: usize, centre: &[Q; 2], ends: [f64; 2]) -> Result<Layout> {
    let along = along_axis(k);
    let outer = section.side(k);
    let mut layout = Layout {
        angles: joint_angles(&outer, centre, ends)?,
        outer,
        breaks: section.breaks[along].clone(),
        ends,
    };
    while let Some(s) = (0..layout.outer.len())
        .find(|&s| (layout.angles[s + 1] - layout.angles[s]).abs() > MAX_PIECE_ANGLE)
    {
        layout.halve(s, centre)?;
    }
    Ok(layout)
}

/// Budget of exact span halvings after a cell certificate fails (rulings
/// of a curved side and its arc piece may cross; halving the span brings
/// the arc split closer to the side's own parametrization). An exhausted
/// budget refuses (`through_cut_cell_not_certified`).
const CERTIFICATE_REFINEMENTS: usize = 32;

/// Why a ring patch was not built.
enum Failure {
    /// The planar certificate of this span's cell failed.
    Cell(usize),
    Other(&'static str),
}

impl From<&'static str> for Failure {
    fn from(e: &'static str) -> Self {
        Failure::Other(e)
    }
}

/// The four ring patches (sides 0..4).
pub(super) fn ring(section: &Section, centre: &[Q; 2], radius: &Q) -> Result<Vec<RingPatch>> {
    let corners = section.corners();
    // Direction angles of the corners in counterclockwise order 0, 1, 2, 3
    // (the parent is positively oriented), unwrapped; phi[4] closes the turn.
    let mut phi = [0.0; 5];
    phi[0] = angle(centre, &corners[0]);
    for k in 1..4 {
        let raw = angle(centre, &corners[k]);
        phi[k] = phi[k - 1] + (raw - phi[k - 1]).rem_euclid(std::f64::consts::TAU);
    }
    phi[4] = phi[0] + std::f64::consts::TAU;
    if phi[3] >= phi[4] {
        return Err("through_cut_corners_not_around_hole");
    }
    // Side k in its parameter order: corners (start, end) and their angles.
    let ends = [
        ((0, 0), (1, 1)),
        ((1, 1), (2, 2)),
        ((3, 3), (2, 2)),
        ((0, 4), (3, 3)),
    ];
    let layouts = (0..4)
        .map(|k| {
            let ((_, pa), (_, pb)) = ends[k];
            layout(section, k, centre, [phi[pa], phi[pb]])
        })
        .collect::<Result<Vec<_>>>()?;
    let mut layouts = layouts;
    // One homogeneous scale for the circle (shared by every corner line):
    // the mean corner weight of the parent, so that the radial
    // parametrization stays close to uniform.
    let scale = corners.iter().map(|h| h[2].clone()).sum::<Q>() / Q::from_integer(4.into());
    let mut refinements = 0;
    loop {
        // Gap of each corner to the nearest joint of its two sides (the
        // same share on both sides keeps every interval inside its
        // neighbours').
        let mut corner_gap = [f64::INFINITY; 4];
        for (k, l) in layouts.iter().enumerate() {
            let ((ca, _), (cb, _)) = ends[k];
            let n = l.angles.len();
            corner_gap[ca] = corner_gap[ca].min((l.angles[1] - l.angles[0]).abs());
            corner_gap[cb] = corner_gap[cb].min((l.angles[n - 1] - l.angles[n - 2]).abs());
        }
        let halves: Vec<Half> = (0..4)
            .map(|c| split_half(phi[c], [corner_gap[c]; 2]))
            .collect();
        let mut patches = Vec::with_capacity(4);
        let mut failed = None;
        for (k, l) in layouts.iter().enumerate() {
            let ((ca, _), (cb, _)) = ends[k];
            match patch(
                section,
                k,
                centre,
                radius,
                &scale,
                l,
                [&halves[ca], &halves[cb]],
            ) {
                Ok(p) => patches.push(p),
                Err(Failure::Cell(s)) => {
                    failed = Some((k, s));
                    break;
                }
                Err(Failure::Other(e)) => return Err(e),
            }
        }
        let Some((k, s)) = failed else {
            return Ok(patches);
        };
        if refinements == CERTIFICATE_REFINEMENTS {
            return Err("through_cut_cell_not_certified");
        }
        layouts[k].halve(s, centre)?;
        refinements += 1;
    }
}

/// Ruled patch between side `k` of the section and the arc facing it: one
/// arc piece per span of the side, split at the directions of its joints.
fn patch(
    section: &Section,
    k: usize,
    centre: &[Q; 2],
    radius: &Q,
    scale: &Q,
    layout: &Layout,
    ends: [&Half; 2],
) -> std::result::Result<RingPatch, Failure> {
    let along = along_axis(k);
    let Layout {
        outer,
        breaks,
        angles,
        ..
    } = layout.clone();
    let sign = (angles[angles.len() - 1] - angles[0]).signum();
    let mut halves: Vec<Half> = vec![ends[0].clone()];
    for j in 1..angles.len() - 1 {
        // In increasing angle: the gaps below and above this joint; a
        // neighbouring corner moves by at most a share of its own (smaller
        // or equal) gap.
        let gaps = [
            (angles[j] - angles[j - 1]).abs(),
            (angles[j + 1] - angles[j]).abs(),
        ];
        let gaps = if sign > 0.0 { gaps } else { [gaps[1], gaps[0]] };
        halves.push(split_half(angles[j], gaps));
    }
    halves.push(ends[1].clone());
    let inner = (0..outer.len())
        .map(|s| {
            if sign > 0.0 {
                arc_piece(centre, radius, &halves[s], &halves[s + 1])
            } else {
                arc_piece(centre, radius, &halves[s + 1], &halves[s]).map(|mut p| {
                    p.reverse();
                    p
                })
            }
        })
        .map(|piece| piece.map(|p| scaled(p, scale)))
        .collect::<Result<Vec<_>>>()?;
    let p = section.degrees[along].max(2);
    let n = outer.len();
    // Rows along the side: [radial 0, radial 1] controls per along index.
    let mut rows: Vec<[H; 2]> = Vec::with_capacity(p * n + 1);
    let mut cells = 0;
    for s in 0..n {
        let o = elevate(&outer[s], p)?;
        let i = elevate(&inner[s], p)?;
        let pair = |m: usize| -> [H; 2] {
            if outer_at_one(k) {
                [i[m].clone(), o[m].clone()]
            } else {
                [o[m].clone(), i[m].clone()]
            }
        };
        // The cell net, u-major.
        let net: Vec<H> = if along == 0 {
            (0..=p).flat_map(pair).collect()
        } else {
            (0..2)
                .flat_map(|r| (0..=p).map(move |m| (r, m)))
                .map(|(r, m)| pair(m)[r].clone())
                .collect()
        };
        let degrees = if along == 0 { [p, 1] } else { [1, p] };
        if !jacobian::certify(degrees, &net, None) {
            return Err(Failure::Cell(s));
        }
        cells += 1;
        let first = if s == 0 { 0 } else { 1 };
        for m in first..=p {
            rows.push(pair(m));
        }
    }
    let unit = vec![Q::zero(), Q::one()];
    let (degrees, breaks, shape, net) = if along == 0 {
        let net = rows.iter().flat_map(|r| r.clone()).collect();
        ([p, 1], [breaks, unit], [rows.len(), 2], net)
    } else {
        let net = (0..2)
            .flat_map(|r| rows.iter().map(move |row| row[r].clone()))
            .collect();
        ([1, p], [unit, breaks], [2, rows.len()], net)
    };
    Ok(RingPatch {
        degrees,
        breaks,
        shape,
        net,
        cells,
    })
}
