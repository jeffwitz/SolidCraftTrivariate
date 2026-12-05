//! Straight cuts that open every hole and every reentrant outline corner.
//!
//! Each contour other than the outline receives up to four cuts, along
//! `+x, -x, +y, -y`, from its extreme piece endpoint in that direction to the
//! first boundary met (an earlier cut is split where it is met). A direction
//! is skipped only when a cut already ends exactly at its anchor. Each reentrant outline corner receives one cut
//! prolonging an incident edge. Directions and anchors are chosen with
//! floating samples (selection); every constructed point is exact: on a
//! straight piece the intersection is rational, on a curved piece the cut
//! ends at the point of a nearby simple rational parameter.

use super::geometry::*;
use super::Contour;
use crate::exact::bezier::Q;
use num_traits::{One, Zero};

/// A straight cut between two exact points of the arrangement.
#[derive(Clone, Debug)]
pub(crate) struct Cut {
    pub from: P,
    pub to: P,
}

const DIRECTIONS: [[i64; 2]; 4] = [[1, 0], [-1, 0], [0, 1], [0, -1]];
const SAMPLES: usize = 64;
/// Relative tolerance of the rational parameter chosen near a floating root.
const PARAMETER_TOLERANCE: f64 = 1e-3;
/// Sine of the smallest admitted angle between a cut and a curve it ends on.
const TANGENTIAL: f64 = 0.2;

enum Hit {
    Piece {
        contour: usize,
        piece: usize,
        t: f64,
    },
    Cut(usize),
}

/// First boundary met by the open ray `a + s d`, `s > 0` (floating).
fn first_hit(contours: &[Contour], cuts: &[Cut], a: [f64; 2], d: [f64; 2]) -> Option<(f64, Hit)> {
    let mut best: Option<(f64, Hit)> = None;
    let scale = 1e-9 * (1.0 + a[0].abs() + a[1].abs());
    let consider = |s: f64, hit: Hit, best: &mut Option<(f64, Hit)>| {
        if s > scale && best.as_ref().map_or(true, |(b, _)| s < *b) {
            *best = Some((s, hit));
        }
    };
    let crossing = |p: [f64; 2], q: [f64; 2]| -> Option<(f64, f64)> {
        let e = [q[0] - p[0], q[1] - p[1]];
        let den = d[0] * e[1] - d[1] * e[0];
        if den.abs() < 1e-300 {
            return None;
        }
        let ap = [p[0] - a[0], p[1] - a[1]];
        let s = (ap[0] * e[1] - ap[1] * e[0]) / den;
        let r = (ap[0] * d[1] - ap[1] * d[0]) / den;
        (-1e-12..=1.0 + 1e-12).contains(&r).then_some((s, r))
    };
    for (c, contour) in contours.iter().enumerate() {
        for (k, piece) in contour.pieces.iter().enumerate() {
            let poly = samples(&piece.controls, SAMPLES);
            let m = poly.len() - 1;
            for i in 0..m {
                if let Some((s, r)) = crossing(poly[i], poly[i + 1]) {
                    let t = (i as f64 + r.clamp(0.0, 1.0)) / m as f64;
                    consider(
                        s,
                        Hit::Piece {
                            contour: c,
                            piece: k,
                            t,
                        },
                        &mut best,
                    );
                }
            }
        }
    }
    for (index, cut) in cuts.iter().enumerate() {
        if let Some((s, _)) = crossing(float_point(&cut.from), float_point(&cut.to)) {
            consider(s, Hit::Cut(index), &mut best);
        }
    }
    best
}

/// Split piece `k` of a contour at an exact parameter; returns the new node.
fn split_piece(contour: &mut Contour, k: usize, t: &Q) -> P {
    let piece = contour.pieces[k].clone();
    let (left, right) = split_at(&piece.controls, t);
    let node = affine(&right[0]);
    contour.pieces[k].controls = left;
    let mut tail = piece.clone();
    tail.controls = right;
    if let Some((span, [a, b])) = &piece.source {
        let middle = a + t * (b - a);
        contour.pieces[k].source = Some((*span, [a.clone(), middle.clone()]));
        tail.source = Some((*span, [middle, b.clone()]));
    }
    contour.pieces.insert(k + 1, tail);
    node
}

/// Exact end point of a cut from `a` along `d` on the piece that it meets.
fn end_point(contours: &mut [Contour], c: usize, k: usize, t: f64, a: &P, d: &P) -> Option<P> {
    let piece = &contours[c].pieces[k];
    let exact_t = if piece.controls.len() == 2 {
        let (p, q) = (affine(&piece.controls[0]), affine(&piece.controls[1]));
        line_segment_parameter(a, d, &p, &q)?
    } else if t <= 2.0 * PARAMETER_TOLERANCE {
        Q::zero()
    } else if t >= 1.0 - 2.0 * PARAMETER_TOLERANCE {
        Q::one()
    } else {
        rational_parameter(t, PARAMETER_TOLERANCE)?
    };
    if exact_t <= Q::zero() {
        return Some(affine(&piece.controls[0]));
    }
    if exact_t >= Q::one() {
        return Some(affine(piece.controls.last()?));
    }
    Some(split_piece(&mut contours[c], k, &exact_t))
}

/// Cut from an exact anchor along an exact direction, if the first boundary
/// met is a contour piece. Returns the cut and the contour it arrives on.
fn cast(
    contours: &mut [Contour],
    cuts: &mut Vec<Cut>,
    anchor: &P,
    d: &P,
) -> Option<(Cut, Option<usize>)> {
    let a = float_point(anchor);
    let df = float_point(d);
    let (_, hit) = first_hit(contours, cuts, a, df)?;
    match hit {
        Hit::Piece { contour, piece, t } => {
            // A cut meeting a curve tangentially would leave a cusp corner.
            let controls = &contours[contour].pieces[piece].controls;
            if controls.len() > 2 {
                let (p, q) = (
                    evaluate(controls, (t - 1e-4).max(0.0)),
                    evaluate(controls, (t + 1e-4).min(1.0)),
                );
                let tangent = [q[0] - p[0], q[1] - p[1]];
                let norm = (tangent[0].hypot(tangent[1])) * df[0].hypot(df[1]);
                if norm == 0.0
                    || ((tangent[0] * df[1] - tangent[1] * df[0]) / norm).abs() < TANGENTIAL
                {
                    return None;
                }
            }
            let to = end_point(contours, contour, piece, t, anchor, d)?;
            Some((
                Cut {
                    from: anchor.clone(),
                    to,
                },
                Some(contour),
            ))
        }
        Hit::Cut(index) => {
            // End on the earlier cut, split exactly at the meeting point.
            let other = cuts[index].clone();
            let t = line_segment_parameter(anchor, d, &other.from, &other.to)?;
            if t <= Q::zero() || t >= Q::one() {
                return None;
            }
            let to: P =
                std::array::from_fn(|k| &other.from[k] + &t * (&other.to[k] - &other.from[k]));
            cuts[index].to = to.clone();
            cuts.push(Cut {
                from: to.clone(),
                to: other.to,
            });
            Some((
                Cut {
                    from: anchor.clone(),
                    to,
                },
                None,
            ))
        }
    }
}

/// Reentrant outline corners and the direction prolonging their incoming
/// edge into the material.
fn reentrant_corners(contours: &[Contour]) -> Vec<(P, P)> {
    let outer = &contours[0];
    let n = outer.pieces.len();
    let orientation = outer.orientation();
    (0..n)
        .filter_map(|i| {
            let incoming = &outer.pieces[(i + n - 1) % n].controls;
            let outgoing = &outer.pieces[i].controls;
            let o = affine(&outgoing[0]);
            let before = affine(&incoming[incoming.len() - 2]);
            let after = affine(&outgoing[1]);
            let u = [&o[0] - &before[0], &o[1] - &before[1]];
            let v = [&after[0] - &o[0], &after[1] - &o[1]];
            let cross = &u[0] * &v[1] - &u[1] * &v[0];
            let reentrant = if orientation > 0.0 {
                cross < Q::zero()
            } else {
                cross > Q::zero()
            };
            reentrant.then_some((o, u))
        })
        .collect()
}

/// All cuts of a section: reentrant outline corners first, then holes.
/// `mirror` reverses the order of tied anchors: the cuts around a polygonal
/// hole turn the other way (both orders are covariant under rotations).
pub(crate) fn cuts(contours: &mut [Contour], mirror: bool) -> Result<Vec<Cut>, &'static str> {
    let mut out: Vec<Cut> = Vec::new();
    let corners = reentrant_corners(contours);
    for (o, d) in corners {
        let (cut, arrived) =
            cast(contours, &mut out, &o, &d).ok_or("section_patches_reentrant_cut_refused")?;
        let _ = arrived;
        out.push(cut);
    }
    for c in 1..contours.len() {
        for dir in DIRECTIONS {
            let d: P = [
                Q::from_integer(dir[0].into()),
                Q::from_integer(dir[1].into()),
            ];
            // Farthest piece endpoints along d, in the order of the direction
            // d turned a quarter counterclockwise (covariant under rotations).
            let along = |p: &P| &p[0] * &d[0] + &p[1] * &d[1];
            let across = |p: &P| &p[1] * &d[0] - &p[0] * &d[1];
            let ends: Vec<P> = contours[c]
                .pieces
                .iter()
                .map(|p| affine(&p.controls[0]))
                .collect();
            let far = ends
                .iter()
                .map(along)
                .max()
                .ok_or("section_patches_empty_contour")?;
            let mut anchors: Vec<P> = ends.into_iter().filter(|p| along(p) == far).collect();
            anchors.sort_by(|p, q| across(q).cmp(&across(p)));
            if mirror {
                anchors.reverse();
            }
            // The preferred anchor already joined by a cut needs no second one.
            if out
                .iter()
                .any(|cut| cut.from == anchors[0] || cut.to == anchors[0])
            {
                continue;
            }
            // A direction without an admissible cut is left out; faces are
            // checked to be simply connected afterwards.
            let joined = |a: &P, out: &[Cut]| out.iter().any(|cut| &cut.from == a || &cut.to == a);
            let Some((cut, arrived)) = anchors
                .iter()
                .filter(|a| !joined(a, &out))
                .collect::<Vec<_>>()
                .into_iter()
                .find_map(|anchor| cast(contours, &mut out, anchor, &d))
            else {
                continue;
            };
            if arrived == Some(c) {
                return Err("section_patches_cut_reenters_its_contour");
            }
            out.push(cut);
        }
    }
    Ok(out)
}

/// Cuts of a conforming layout: the same rays (reentrant outline corners,
/// four axis directions per hole or pocket contour), each stopping only on
/// contours; cuts crossing each other are split at the exact crossing
/// (X nodes, never T junctions) and coincident parts are merged.
pub(crate) fn conforming_cuts(contours: &mut [Contour]) -> Result<Vec<Cut>, &'static str> {
    let mut raw = Vec::new();
    for (o, d) in reentrant_corners(contours) {
        let (cut, _) = cast(contours, &mut Vec::new(), &o, &d)
            .ok_or("section_patches_reentrant_cut_refused")?;
        raw.push(cut);
    }
    for c in 1..contours.len() {
        for dir in DIRECTIONS {
            let d: P = [
                Q::from_integer(dir[0].into()),
                Q::from_integer(dir[1].into()),
            ];
            let along = |p: &P| &p[0] * &d[0] + &p[1] * &d[1];
            let across = |p: &P| &p[1] * &d[0] - &p[0] * &d[1];
            let ends: Vec<P> = contours[c]
                .pieces
                .iter()
                .map(|p| affine(&p.controls[0]))
                .collect();
            let far = ends
                .iter()
                .map(along)
                .max()
                .ok_or("section_patches_empty_contour")?;
            let mut anchors: Vec<P> = ends.into_iter().filter(|p| along(p) == far).collect();
            anchors.sort_by(|p, q| across(q).cmp(&across(p)));
            if let Some((cut, _)) = anchors
                .iter()
                .find_map(|anchor| cast(contours, &mut Vec::new(), anchor, &d))
            {
                raw.push(cut);
            }
        }
    }
    Ok(split_crossings(&raw))
}

fn cross(a: &P, b: &P) -> Q {
    &a[0] * &b[1] - &a[1] * &b[0]
}

/// Split straight cuts at their mutual crossings and at the endpoints of
/// collinear overlaps; keep each resulting segment once.
fn split_crossings(raw: &[Cut]) -> Vec<Cut> {
    let mut out: Vec<Cut> = Vec::new();
    let mut seen = std::collections::BTreeSet::new();
    for (i, a) in raw.iter().enumerate() {
        let da: P = [&a.to[0] - &a.from[0], &a.to[1] - &a.from[1]];
        let mut params = vec![Q::zero(), Q::one()];
        for (j, b) in raw.iter().enumerate() {
            if i == j {
                continue;
            }
            let db: P = [&b.to[0] - &b.from[0], &b.to[1] - &b.from[1]];
            let ab: P = [&b.from[0] - &a.from[0], &b.from[1] - &a.from[1]];
            let den = cross(&da, &db);
            if den.is_zero() {
                if !cross(&da, &ab).is_zero() {
                    continue; // parallel, distinct lines
                }
                let len2 = &da[0] * &da[0] + &da[1] * &da[1];
                for p in [&b.from, &b.to] {
                    let t = ((&p[0] - &a.from[0]) * &da[0] + (&p[1] - &a.from[1]) * &da[1]) / &len2;
                    if t > Q::zero() && t < Q::one() {
                        params.push(t);
                    }
                }
                continue;
            }
            let s = cross(&ab, &db) / &den;
            let t = cross(&ab, &da) / &den;
            if s > Q::zero() && s < Q::one() && t >= Q::zero() && t <= Q::one() {
                params.push(s);
            }
        }
        params.sort();
        params.dedup();
        for w in params.windows(2) {
            let at = |t: &Q| -> P { std::array::from_fn(|k| &a.from[k] + t * &da[k]) };
            let (p, q) = (at(&w[0]), at(&w[1]));
            let key = if p <= q {
                [p.clone(), q.clone()]
            } else {
                [q.clone(), p.clone()]
            };
            if seen.insert(key) {
                out.push(Cut { from: p, to: q });
            }
        }
    }
    out
}
