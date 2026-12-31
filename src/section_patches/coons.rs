//! One tensor patch per face: four sides made of the exact face pieces, a
//! rational Coons map built cell by cell, extrusion and certification.
//!
//! The four patch corners are the face nodes with the largest left turns
//! (selection). Each side is a chain of pieces joined C0; its breakpoints get
//! simple rational parameters proportional to the piece lengths. Every piece
//! is first given unit end weights by an exact linear weight factor, so all
//! corners have the same homogeneous value on every side and the homogeneous
//! Coons combination interpolates the four sides exactly. Cells are the
//! products of the merged breakpoints of opposite sides; within a cell all
//! terms are Bézier, elevated to common degrees and summed exactly.

use super::geometry::*;
use crate::exact::bezier::{elevate, multiply_linear, restrict, Q};
use crate::spatial_certificate::{certify_spatial, CertificateBudget, CertificateStatus};
use num_traits::{One, Zero};

/// One extruded Bézier cell of a patch: degrees `[u, v, 1]`, integer
/// homogeneous `[X, Y, Z, W]` controls, `w` (the extrusion) fastest.
#[derive(Clone, Debug)]
pub struct PatchCell {
    pub degrees: [usize; 3],
    pub controls: Vec<[i64; 4]>,
}

/// Where a face piece lies on the patch boundary.
#[derive(Clone, Debug)]
pub struct SidePiece {
    /// 0: `v = 0`, 1: `u = 1`, 2: `v = 1`, 3: `u = 0`.
    pub side: usize,
    /// Parameter interval along the side (`u` for sides 0, 2; `v` otherwise).
    pub interval: [Q; 2],
    /// Index of the face piece it comes from.
    pub origin: usize,
    /// The side parameter runs along the face boundary orientation.
    pub forward: bool,
    /// Part of the face piece it covers, along the face boundary.
    pub fraction: [Q; 2],
}

#[derive(Clone, Debug)]
pub struct CoonsPatch {
    /// Breakpoints along `u` and `v` (C0 joints of the cells).
    pub u_breaks: Vec<Q>,
    pub v_breaks: Vec<Q>,
    pub cells: Vec<PatchCell>,
    /// Exact planar homogeneous nets of the cells (`u` major), with degrees.
    pub nets: Vec<([usize; 2], Vec<H>)>,
    pub layout: Vec<SidePiece>,
    pub status: CertificateStatus,
    pub reason: Option<&'static str>,
}

/// A side: pieces oriented along the side and their parameter breakpoints.
struct Side {
    pieces: Vec<Vec<H>>,
    breaks: Vec<Q>,
}

/// Pieces of a chain rescaled by constants so that consecutive pieces share
/// their homogeneous joint exactly (no degree change).
fn chained(pieces: &[Vec<H>]) -> Vec<Vec<H>> {
    let mut out: Vec<Vec<H>> = Vec::with_capacity(pieces.len());
    for p in pieces {
        let scaled = match out.last() {
            None => p.clone(),
            Some(prev) => {
                let k = &prev.last().unwrap()[2] / &p[0][2];
                p.iter().map(|h| h.clone().map(|v| v * &k)).collect()
            }
        };
        out.push(scaled);
    }
    out
}

fn scale(side: &mut Side, k: &Q) {
    for p in &mut side.pieces {
        for h in p.iter_mut() {
            for v in h.iter_mut() {
                *v *= k;
            }
        }
    }
}

/// Make the four corners homogeneously consistent: constant scales around
/// the corner loop, and one linear factor `(1 - t) a + t b` (along its own
/// parameter) on the side where it raises the patch degree least, to close
/// the loop. Sides: 0 bottom c0->c1, 1 right c1->c2, 2 top c3->c2, 3 left
/// c0->c3.
fn gauge(sides: &mut [Side; 4]) -> Result<(), &'static str> {
    // Loop order c0 -0-> c1 -1-> c2 -2(reversed)-> c3 -3(reversed)-> c0:
    // weight at entry and exit corner of each side in that order.
    let w = |s: &Side, end: bool| -> Q {
        if end {
            s.pieces.last().unwrap().last().unwrap()[2].clone()
        } else {
            s.pieces[0][0][2].clone()
        }
    };
    let reversed = [false, false, true, true];
    let entry = |s: &Side, k: usize| w(s, reversed[k]);
    let exit = |s: &Side, k: usize| w(s, !reversed[k]);
    let degree = |s: &Side| s.pieces.iter().map(|p| p.len() - 1).max().unwrap_or(1);
    // The side whose degree increase matters least (its opposite side is at
    // least as high).
    let x = (0..4)
        .min_by_key(|&k| {
            let (d, o) = (degree(&sides[k]), degree(&sides[(k + 2) % 4]));
            ((d + 1).max(o) - d.max(o), k)
        })
        .unwrap();
    let mut scales = [Q::one(), Q::one(), Q::one(), Q::one()];
    let mut k = (x + 1) % 4;
    while k != x {
        let next = (k + 1) % 4;
        if next != x {
            scales[next] = &scales[k] * exit(&sides[k], k) / entry(&sides[next], next);
        }
        k = next;
    }
    let prev = (x + 3) % 4;
    scales[x] = &scales[prev] * exit(&sides[prev], prev) / entry(&sides[x], x);
    for k in 0..4 {
        let factor = scales[k].clone();
        scale(&mut sides[k], &factor);
    }
    let after = (x + 1) % 4;
    let f_exit = entry(&sides[after], after) / exit(&sides[x], x);
    if f_exit.is_one() {
        return Ok(());
    }
    // Linear factor along the side parameter: 1 at the entry corner, f_exit
    // at the exit corner.
    let (at0, at1) = if reversed[x] {
        (f_exit, Q::one())
    } else {
        (Q::one(), f_exit)
    };
    let side = &mut sides[x];
    let n = side.pieces.len();
    for i in 0..n {
        let (a, b) = (&side.breaks[i], &side.breaks[i + 1]);
        let fa = &at0 + (&at1 - &at0) * a;
        let fb = &at0 + (&at1 - &at0) * b;
        side.pieces[i] = multiply_linear(&side.pieces[i], &fa, &fb)?;
    }
    Ok(())
}

pub(crate) fn length(piece: &[H]) -> f64 {
    let s = samples(piece, 16);
    s.windows(2)
        .map(|w| ((w[1][0] - w[0][0]).powi(2) + (w[1][1] - w[0][1]).powi(2)).sqrt())
        .sum()
}

fn side(pieces: Vec<Vec<H>>) -> Result<Side, &'static str> {
    let pieces = chained(&pieces);
    let lengths: Vec<f64> = pieces.iter().map(|p| length(p)).collect();
    let total: f64 = lengths.iter().sum();
    let mut breaks = vec![Q::zero()];
    let mut acc = 0.0;
    for (i, l) in lengths.iter().enumerate().take(pieces.len() - 1) {
        acc += l;
        let target = acc / total;
        let slack = lengths[i].min(lengths[i + 1]) / total * 0.45;
        let previous = float(breaks.last().unwrap());
        let q = dyadic_between((target - slack).max(previous), target + slack)
            .ok_or("section_patches_parameter")?;
        if &q <= breaks.last().unwrap() || q >= Q::one() {
            return Err("section_patches_parameter");
        }
        breaks.push(q);
    }
    breaks.push(Q::one());
    Ok(Side { pieces, breaks })
}

/// Floating samples of the planar Jacobian of a cell are all positive
/// (selection only: a fast rejection before the exact certificate).
fn sampled_positive(cell: &PatchCell) -> bool {
    let [pu, pv, _] = cell.degrees;
    // Planar homogeneous controls at the lower extrusion level.
    let net: Vec<[f64; 3]> = (0..=pu)
        .flat_map(|i| (0..=pv).map(move |j| (i, j)))
        .map(|(i, j)| {
            let c = cell.controls[(i * (pv + 1) + j) * 2];
            [c[0] as f64, c[1] as f64, c[3] as f64]
        })
        .collect();
    let bernstein = |n: usize, t: f64| -> Vec<f64> {
        let mut b = vec![1.0];
        for _ in 0..n {
            let mut next = vec![0.0; b.len() + 1];
            for (k, v) in b.iter().enumerate() {
                next[k] += v * (1.0 - t);
                next[k + 1] += v * t;
            }
            b = next;
        }
        b
    };
    let point = |u: f64, v: f64| -> [f64; 2] {
        let (bu, bv) = (bernstein(pu, u), bernstein(pv, v));
        let mut h = [0.0; 3];
        for i in 0..=pu {
            for j in 0..=pv {
                for k in 0..3 {
                    h[k] += bu[i] * bv[j] * net[i * (pv + 1) + j][k];
                }
            }
        }
        [h[0] / h[2], h[1] / h[2]]
    };
    const N: usize = 8;
    const STEP: f64 = 1e-4;
    (0..=N).all(|a| {
        (0..=N).all(|b| {
            let u = 0.02 + 0.96 * a as f64 / N as f64;
            let v = 0.02 + 0.96 * b as f64 / N as f64;
            let p = point(u, v);
            let pu_ = point(u + STEP, v);
            let pv_ = point(u, v + STEP);
            let du = [pu_[0] - p[0], pu_[1] - p[1]];
            let dv = [pv_[0] - p[0], pv_[1] - p[1]];
            du[0] * dv[1] - du[1] * dv[0] > 0.0
        })
    })
}

/// The dyadic rational `k / 2^m` with the smallest `m` strictly inside
/// `(lo, hi)`: breakpoints of every side share power-of-two denominators,
/// which keeps the exact cell nets small.
pub(crate) fn dyadic_between(lo: f64, hi: f64) -> Option<Q> {
    (1..=30u32).find_map(|m| {
        let scale = f64::from(1u32 << m);
        let k = (lo * scale).floor() + 1.0;
        (k / scale < hi).then(|| Q::new((k as i64).into(), (1i64 << m).into()))
    })
}

/// Restriction of a side to `[a, b]` (inside one piece), as a Bézier.
fn on(side: &Side, a: &Q, b: &Q) -> Result<Vec<H>, &'static str> {
    let k = (0..side.pieces.len())
        .find(|&k| &side.breaks[k] <= a && b <= &side.breaks[k + 1])
        .ok_or("section_patches_cell_outside_side")?;
    let span = &side.breaks[k + 1] - &side.breaks[k];
    let local = |t: &Q| (t - &side.breaks[k]) / &span;
    restrict(&side.pieces[k], &local(a), &local(b))
}

fn merged(a: &[Q], b: &[Q]) -> Vec<Q> {
    let mut all: Vec<Q> = a.iter().chain(b).cloned().collect();
    all.sort();
    all.dedup();
    all
}

// The local coefficients of the affine span parameter in degree n.
fn parameters(a: &Q, b: &Q, n: usize) -> Vec<Q> {
    let (a, b) = ([a.clone()], [b.clone()]);
    (0..=n)
        .map(|i| {
            let [v] = crate::exact::vector::lerp(&a, &b, &Q::new(i.into(), n.max(1).into()));
            v
        })
        .collect()
}

/// Candidate corner sets, best first: quadruples among the nodes with the
/// largest left turns, ordered by their total turn (selection only).
fn corner_sets(sides: &[Vec<H>]) -> Vec<[usize; 4]> {
    let n = sides.len();
    if n < 4 {
        return Vec::new();
    }
    let turn = |i: usize| {
        let prev = &sides[(i + n - 1) % n];
        let next = &sides[i];
        let a = float_point(&affine(&prev[prev.len() - 2]));
        let b = float_point(&affine(&next[0]));
        let c = float_point(&affine(&next[1]));
        turning(a, b, c)
    };
    let turns: Vec<f64> = (0..n).map(turn).collect();
    // Turning angles are float diagnostics of the control polygons: they
    // are compared at `TURN_RESOLUTION` (a smooth joint inside an arc rounds
    // to about 1e-17 rather than 0).
    let rank = |t: f64| (t / TURN_RESOLUTION).round() as i64;
    // At equal turning, prefer corners at junctions over corners inside a
    // curve (both adjacent pieces curved): a cap offset may collapse a
    // circular arc to its centre, and a corner inside the arc would put the
    // collapse on two adjacent sides of one cell (the Coons map then folds
    // there); a corner at the arc's end leaves a single collapsed side.
    // Applied from the candidate preselection on, so that junctions are not
    // dropped before the sets are compared.
    let straight = |p: &Vec<H>| {
        let a = affine(&p[0]);
        let d = crate::exact::planar::sub(&affine(p.last().unwrap()), &a);
        p.iter().all(|h| {
            crate::exact::planar::cross2(&d, &crate::exact::planar::sub(&affine(h), &a)).is_zero()
        })
    };
    let inside: Vec<bool> = (0..n)
        .map(|i| !straight(&sides[(i + n - 1) % n]) && !straight(&sides[i]))
        .collect();
    let mut order: Vec<usize> = (0..n).collect();
    order.sort_by(|&x, &y| {
        rank(turns[y])
            .cmp(&rank(turns[x]))
            .then(inside[x].cmp(&inside[y]))
            .then(x.cmp(&y))
    });
    order.truncate(CORNER_CANDIDATES);
    let mut sets = Vec::new();
    let m = order.len();
    for a in 0..m {
        for b in a + 1..m {
            for c in b + 1..m {
                for d in c + 1..m {
                    let mut set = [order[a], order[b], order[c], order[d]];
                    set.sort();
                    sets.push(set);
                }
            }
        }
    }
    let total = |s: &[usize; 4]| rank(s.iter().map(|&i| turns[i]).sum());
    let inner = |s: &[usize; 4]| s.iter().filter(|&&i| inside[i]).count();
    sets.sort_by(|x, y| {
        total(y)
            .cmp(&total(x))
            .then(inner(x).cmp(&inner(y)))
            .then(x.cmp(y))
    });
    sets
}

/// Resolution (radians) at which corner sets compare their total turning.
const TURN_RESOLUTION: f64 = 1e-9;

const BUDGET: CertificateBudget = CertificateBudget {
    max_leaves: 1 << 16,
    max_depth: 24,
};

/// The face boundary is exactly smooth at node `i`: the incoming and the
/// outgoing tangents are collinear and of the same direction.
pub(crate) fn smooth_at(pieces: &[Part], i: usize) -> bool {
    let n = pieces.len();
    let prev = &pieces[(i + n - 1) % n].0;
    let next = &pieces[i].0;
    let o = affine(&next[0]);
    let a = affine(&prev[prev.len() - 2]);
    let b = affine(&next[1]);
    let u = [&o[0] - &a[0], &o[1] - &a[1]];
    let v = [&b[0] - &o[0], &b[1] - &o[1]];
    (&u[0] * &v[1] - &u[1] * &v[0]).is_zero() && (&u[0] * &v[0] + &u[1] * &v[1]) > Q::zero()
}

/// Nodes considered as patch corners.
const CORNER_CANDIDATES: usize = 7;

/// A piece of a face boundary: controls, index of the face piece, and the
/// part of that face piece it covers.
pub(crate) type Part = (Vec<H>, usize, [Q; 2]);

/// Split face pieces in two until the face has at least four nodes; each
/// piece keeps the index of the face piece it comes from.
fn enough_nodes(pieces: Vec<Vec<H>>) -> Vec<Part> {
    let whole = [Q::zero(), Q::one()];
    let mut pieces: Vec<Part> = pieces
        .into_iter()
        .zip(0..)
        .map(|(p, o)| (p, o, whole.clone()))
        .collect();
    while pieces.len() < 4 {
        let longest = (0..pieces.len())
            .max_by(|&a, &b| {
                length(&pieces[a].0)
                    .partial_cmp(&length(&pieces[b].0))
                    .unwrap()
            })
            .unwrap();
        let (_, origin, [a, b]) = pieces[longest].clone();
        let (l, r) = split_at(&pieces[longest].0, &Q::new(1.into(), 2.into()));
        let middle = (&a + &b) / Q::from_integer(2.into());
        pieces.splice(
            longest..=longest,
            [(l, origin, [a, middle.clone()]), (r, origin, [middle, b])],
        );
    }
    pieces
}

/// The first certified patch over the candidate corner sets; otherwise the
/// first constructed one with its certificate status.
pub(crate) fn patch(face_pieces: Vec<Vec<H>>, z: [Q; 2]) -> Result<CoonsPatch, &'static str> {
    let pieces = enough_nodes(face_pieces);
    let geometry: Vec<Vec<H>> = pieces.iter().map(|(p, _, _)| p.clone()).collect();
    let mut first: Option<Result<CoonsPatch, &'static str>> = None;
    for c in corner_sets(&geometry) {
        let candidate = patch_with(&pieces, c, &z, None);
        if matches!(&candidate, Ok(p) if p.status == CertificateStatus::Valid) {
            return candidate;
        }
        first.get_or_insert(candidate);
    }
    first.unwrap_or(Err("section_patches_corners"))
}

/// Imposed side breakpoints and patch knots (conforming layouts: every
/// chord carries one knot vector).
#[derive(Clone, Debug)]
pub(crate) struct Forced {
    /// Breakpoints of each side in its Coons parameter (sides 0..4).
    pub breaks: [Vec<Q>; 4],
    pub u: Vec<Q>,
    pub v: Vec<Q>,
}

/// The first candidate corner set whose patch certifies with its own side
/// parameters (otherwise the first candidate).
pub(crate) fn certified_corners(parts: &[Part]) -> Option<[usize; 4]> {
    let geometry: Vec<Vec<H>> = parts.iter().map(|(p, _, _)| p.clone()).collect();
    let unit = [Q::zero(), Q::one()];
    let sets = corner_sets(&geometry);
    sets.iter()
        .copied()
        .find(|&c| matches!(patch_with(parts, c, &unit, None), Ok(p) if p.status == CertificateStatus::Valid))
        .or_else(|| sets.first().copied())
}

/// A patch on given corners with imposed breaks and knots.
pub(crate) fn patch_forced(
    pieces: &[Part],
    c: [usize; 4],
    z: &[Q; 2],
    forced: &Forced,
) -> Result<CoonsPatch, &'static str> {
    patch_with(pieces, c, z, Some(forced))
}

fn patch_with(
    pieces: &[Part],
    c: [usize; 4],
    z: &[Q; 2],
    forced: Option<&Forced>,
) -> Result<CoonsPatch, &'static str> {
    patch_nets(pieces, c, z, forced, true)
}

/// The exact planar nets of a forced layout only (no integer cells, no
/// certificate): for sections certified by the caller.
pub(crate) fn nets_forced(
    pieces: &[Part],
    c: [usize; 4],
    z: &[Q; 2],
    forced: &Forced,
) -> Result<CoonsPatch, &'static str> {
    patch_nets(pieces, c, z, Some(forced), false)
}

fn patch_nets(
    pieces: &[Part],
    c: [usize; 4],
    z: &[Q; 2],
    forced: Option<&Forced>,
    certify: bool,
) -> Result<CoonsPatch, &'static str> {
    let n = pieces.len();
    let chain = |from: usize, to: usize| -> Vec<Part> {
        let mut out = Vec::new();
        let mut i = from;
        while i != to {
            out.push(pieces[i].clone());
            i = (i + 1) % n;
        }
        out
    };
    let reversed = |chain: Vec<Part>| -> Vec<Part> {
        chain
            .into_iter()
            .rev()
            .map(|(p, o, f)| (p.into_iter().rev().collect(), o, f))
            .collect()
    };
    let chains = [
        (chain(c[0], c[1]), true),
        (chain(c[1], c[2]), true),
        (reversed(chain(c[2], c[3])), false),
        (reversed(chain(c[3], c[0])), false),
    ];
    let mut layout = Vec::new();
    let mut sides = Vec::new();
    for (index, (pieces, forward)) in chains.into_iter().enumerate() {
        let origins: Vec<(usize, [Q; 2])> =
            pieces.iter().map(|(_, o, f)| (*o, f.clone())).collect();
        let geometry: Vec<Vec<H>> = pieces.into_iter().map(|(p, _, _)| p).collect();
        let s = match forced {
            None => side(geometry)?,
            Some(f) => {
                if f.breaks[index].len() != geometry.len() + 1 {
                    return Err("section_patches_forced_breaks");
                }
                Side {
                    pieces: chained(&geometry),
                    breaks: f.breaks[index].clone(),
                }
            }
        };
        for (k, (origin, fraction)) in origins.into_iter().enumerate() {
            layout.push(SidePiece {
                side: index,
                interval: [s.breaks[k].clone(), s.breaks[k + 1].clone()],
                origin,
                forward,
                fraction,
            });
        }
        sides.push(s);
    }
    let mut sides: [Side; 4] = sides.try_into().map_err(|_| "section_patches_sides")?;
    gauge(&mut sides)?;
    let [bottom, right, top, left] = sides;
    let corner = |s: &Side, end: bool| -> H {
        if end {
            s.pieces.last().unwrap().last().unwrap().clone()
        } else {
            s.pieces[0][0].clone()
        }
    };
    let (p00, p10, p01, p11) = (
        corner(&bottom, false),
        corner(&bottom, true),
        corner(&top, false),
        corner(&top, true),
    );
    let (u_breaks, v_breaks) = match forced {
        None => (
            merged(&bottom.breaks, &top.breaks),
            merged(&left.breaks, &right.breaks),
        ),
        Some(f) => (f.u.clone(), f.v.clone()),
    };
    // Patch corners on an exactly smooth boundary point (angle pi): the
    // Jacobian vanishes there (decision D4); patch corner k = c[k] sits at
    // (u, v) = (0,0), (1,0), (1,1), (0,1).
    let singular: Vec<[bool; 2]> = (0..4)
        .filter(|&k| smooth_at(pieces, c[k]))
        .map(|k| [[false, false], [true, false], [true, true], [false, true]][k])
        .collect();
    let mut cells = Vec::new();
    let mut nets = Vec::new();
    let mut status = CertificateStatus::Valid;
    let mut reason = None;
    for iu in 0..u_breaks.len() - 1 {
        for iv in 0..v_breaks.len() - 1 {
            let (u0, u1) = (&u_breaks[iu], &u_breaks[iu + 1]);
            let (v0, v1) = (&v_breaks[iv], &v_breaks[iv + 1]);
            let (b, t) = (on(&bottom, u0, u1)?, on(&top, u0, u1)?);
            let (l, r) = (on(&left, v0, v1)?, on(&right, v0, v1)?);
            let pu = (b.len().max(t.len()) - 1).max(1);
            let pv = (l.len().max(r.len()) - 1).max(1);
            let (b, t, l, r) = (
                elevate(&b, pu)?,
                elevate(&t, pu)?,
                elevate(&l, pv)?,
                elevate(&r, pv)?,
            );
            // In homogeneous coordinates first subtract each corner chord
            // from its side, then blend these residuals across the patch.
            // This is the same bilinear correction for every (i,j). Reuse
            // it across the row and avoid building discarded 3D controls.
            use crate::exact::vector::{add3_q, lerp};
            let mut net = Vec::new();
            if certify {
                net.reserve((pu + 1) * (pv + 1) * 2);
            }
            let mut planar: Vec<H> = Vec::with_capacity((pu + 1) * (pv + 1));
            let vs = parameters(v0, v1, pv);
            for (i, u) in parameters(u0, u1, pu).iter().enumerate() {
                let chord = lerp(&p00, &p10, u);
                let base: H = std::array::from_fn(|k| &b[i][k] - &chord[k]);
                let chord = lerp(&p01, &p11, u);
                let top: H = std::array::from_fn(|k| &t[i][k] - &chord[k]);
                for (j, v) in vs.iter().enumerate() {
                    let h = add3_q(&lerp(&l[j], &r[j], u), &lerp(&base, &top, v));
                    if h[2] <= Q::zero() {
                        return Err("section_patches_nonpositive_weight");
                    }
                    if certify {
                        for zk in z {
                            net.push([h[0].clone(), h[1].clone(), zk * &h[2], h[2].clone()]);
                        }
                    }
                    planar.push(h);
                }
            }
            nets.push(([pu, pv], planar));
            if certify {
                let controls = crate::curved_skeleton::integral_controls(&net)?;
                cells.push(PatchCell {
                    degrees: [pu, pv, 1],
                    controls,
                });
            }
        }
    }
    // Fast rejection by sampling (selection only); the proof is exact.
    if !cells.iter().all(sampled_positive) {
        status = CertificateStatus::Invalid;
        reason = Some("section_patches_sampled_jacobian_not_positive");
    } else {
        let (nu, nv) = (u_breaks.len() - 1, v_breaks.len() - 1);
        for (index, cell) in cells.iter().enumerate() {
            let certificate = certify_spatial(cell.degrees, &cell.controls, BUDGET);
            if certificate.status == CertificateStatus::Valid {
                continue;
            }
            // A cell at a singular patch corner: exact certificate admitting
            // the zero at that corner only.
            let (iu, iv) = (index / nv, index % nv);
            let corner = singular.iter().copied().find(|[u, v]| {
                (if *u { iu == nu - 1 } else { iu == 0 })
                    && (if *v { iv == nv - 1 } else { iv == 0 })
            });
            // Exact Bernstein certificate (any degree), admitting the zero
            // at a singular patch corner of this cell if there is one.
            let (degrees, net) = &nets[index];
            if super::jacobian::certify(*degrees, net, corner) {
                continue;
            }
            status = certificate.status;
            reason = certificate
                .reason
                .or(Some("section_patches_cell_not_certified"));
            break;
        }
    }
    Ok(CoonsPatch {
        u_breaks,
        v_breaks,
        cells,
        nets,
        layout,
        status,
        reason,
    })
}

#[cfg(test)]
mod row_tests;
