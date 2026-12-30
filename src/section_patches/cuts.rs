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

pub(crate) mod chambers;
pub(crate) mod chords;
pub(crate) mod collar;
mod projected;
use super::geometry::*;
use super::{Contour, CornerPlan};
use crate::exact::bezier::Q;
use crate::exact::planar::{cross2 as cross, dot, sub};
use num_traits::{One, Zero};

/// A straight cut between two exact points of the arrangement.
#[derive(Clone, Debug, PartialEq)]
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
pub(super) fn split_piece(contour: &mut Contour, k: usize, t: &Q) -> P {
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
            // Exactly at an end of the earlier cut: end on that node.
            if t.is_zero() || t.is_one() {
                let to = if t.is_zero() { other.from } else { other.to };
                if &to == anchor {
                    return None;
                }
                return Some((
                    Cut {
                        from: anchor.clone(),
                        to,
                    },
                    None,
                ));
            }
            if t < Q::zero() || t > Q::one() {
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
    reentrant_corner_edges(contours)
        .into_iter()
        .map(|(o, u, _)| (o, u))
        .collect()
}

/// Concave curved pieces of the outline (their control polygon turns
/// against the outline orientation at every control): rounded reentrant
/// corners. Returns, per arc, the two cut options in order: from its end
/// along its start tangent (the incoming direction of the rounded corner),
/// and from its start along its reversed end tangent.
fn concave_arcs(contours: &[Contour]) -> Vec<[(P, P); 2]> {
    let orientation = contours[0].orientation();
    contours[0]
        .pieces
        .iter()
        .filter_map(|piece| {
            let points: Vec<P> = piece.controls.iter().map(affine).collect();
            let concave = points.len() > 2
                && points.windows(3).all(|w| {
                    let u = [&w[1][0] - &w[0][0], &w[1][1] - &w[0][1]];
                    let v = [&w[2][0] - &w[1][0], &w[2][1] - &w[1][1]];
                    let cross = &u[0] * &v[1] - &u[1] * &v[0];
                    if orientation > 0.0 {
                        cross < Q::zero()
                    } else {
                        cross > Q::zero()
                    }
                });
            if !concave {
                return None;
            }
            let n = points.len();
            let start: P = [&points[1][0] - &points[0][0], &points[1][1] - &points[0][1]];
            let end: P = [
                &points[n - 2][0] - &points[n - 1][0],
                &points[n - 2][1] - &points[n - 1][1],
            ];
            Some([(points[n - 1].clone(), start), (points[0].clone(), end)])
        })
        .collect()
}

/// Reentrant outline corners with the directions of their incoming and
/// outgoing edges.
pub(crate) fn has_inner_recess(contours: &[Contour]) -> bool {
    contours.len() > 2
        && contours[1..]
            .iter()
            .any(|hole| !reentrant_corner_edges(std::slice::from_ref(hole)).is_empty())
}

fn reentrant_corner_edges(contours: &[Contour]) -> Vec<(P, P, P)> {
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
            let a = &outer.pieces[(i + n - 1) % n];
            let b = &outer.pieces[i];
            let continuation = incoming.len() == 2
                && outgoing.len() == 2
                && super::common_line((&a.entity, &a.source), (&b.entity, &b.source));
            (reentrant && !continuation).then_some((o, u, v))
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

/// Split straight cuts at their mutual crossings and at the endpoints of
/// collinear overlaps; keep each resulting segment once.
pub(crate) fn split_crossings(raw: &[Cut]) -> Vec<Cut> {
    let mut out: Vec<Cut> = Vec::new();
    let mut seen = std::collections::BTreeSet::new();
    for (i, a) in raw.iter().enumerate() {
        let da = sub(&a.to, &a.from);
        let mut params = vec![Q::zero(), Q::one()];
        for (j, b) in raw.iter().enumerate() {
            if i == j {
                continue;
            }
            let db = sub(&b.to, &b.from);
            let ab = sub(&b.from, &a.from);
            let den = cross(&da, &db);
            if den.is_zero() {
                if !cross(&da, &ab).is_zero() {
                    continue; // parallel, distinct lines
                }
                let len2 = dot(&da, &da);
                for p in [&b.from, &b.to] {
                    let t = dot(&sub(p, &a.from), &da) / &len2;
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

/// Floating bounding box `[[xmin, xmax], [ymin, ymax]]` of a contour.
fn bounds(contour: &Contour) -> [[f64; 2]; 2] {
    let mut b = [[f64::INFINITY, f64::NEG_INFINITY]; 2];
    for piece in &contour.pieces {
        for p in samples(&piece.controls, 32) {
            for k in 0..2 {
                b[k][0] = b[k][0].min(p[k]);
                b[k][1] = b[k][1].max(p[k]);
            }
        }
    }
    b
}

/// Separate the holes `group` by axis lines placed in the widest gap
/// between their extents (recursively, like a k-d tree): each line is cast
/// from an exact dyadic seed point both ways to the first contour or
/// earlier cut, so every final face contains at most one hole.
pub(crate) fn separate(
    contours: &mut [Contour],
    cuts: &mut Vec<Cut>,
    group: Vec<usize>,
    placement: Placement,
) -> Result<(), &'static str> {
    if group.len() < 2 {
        return Ok(());
    }
    // Exact extents from the control points (their hull contains the
    // curve): covariant under translations, quarter turns and scaling.
    let exact_bounds = |c: usize| -> [[Q; 2]; 2] {
        let points: Vec<P> = contours[c]
            .pieces
            .iter()
            .flat_map(|p| p.controls.iter().map(affine))
            .collect();
        std::array::from_fn(|k| {
            let lo = points.iter().map(|p| p[k].clone()).min().unwrap();
            let hi = points.iter().map(|p| p[k].clone()).max().unwrap();
            [lo, hi]
        })
    };
    let boxes: Vec<[[Q; 2]; 2]> = group.iter().map(|&c| exact_bounds(c)).collect();
    let mut best: Option<(Q, usize, Q, Q, Vec<usize>, Vec<usize>)> = None;
    for axis in 0..2 {
        let mut order: Vec<usize> = (0..group.len()).collect();
        order.sort_by(|&a, &b| boxes[a][axis][0].cmp(&boxes[b][axis][0]).then(a.cmp(&b)));
        let mut reach: Option<Q> = None;
        for k in 0..order.len() - 1 {
            let top = boxes[order[k]][axis][1].clone();
            reach = Some(reach.map_or(top.clone(), |r| r.max(top)));
            let r = reach.clone().unwrap();
            let next = boxes[order[k + 1]][axis][0].clone();
            let gap = &next - &r;
            if gap > Q::zero() && best.as_ref().is_none_or(|b| gap > b.0) {
                let left = order[..=k].iter().map(|&i| group[i]).collect();
                let right = order[k + 1..].iter().map(|&i| group[i]).collect();
                best = Some((gap, axis, r, next, left, right));
            }
        }
    }
    let Some((_, axis, lo, hi, left, right)) = best else {
        if matches!(placement, Placement::Projected | Placement::Diagonal)
            && contours[0]
                .pieces
                .iter()
                .all(|p| p.controls.len() == 2 && p.controls[0][2] == p.controls[1][2])
        {
            return projected::split(contours, cuts, &group, &boxes, placement);
        }
        return Err("section_patches_holes_not_separable");
    };
    let half = Q::new(1.into(), 2.into());
    let at = (&lo + &hi) * &half;
    if placement == Placement::Chords {
        chords::separate(contours, cuts, axis, &at, [&left, &right])
            .ok_or("section_patches_no_material_separator")?;
    } else {
        cast_separator(contours, cuts, axis, at, &boxes)?;
    }
    separate(contours, cuts, left, placement)?;
    separate(contours, cuts, right, placement)
}

/// The protected L1 proposal and curved contours keep the ray construction.
fn cast_separator(
    contours: &mut [Contour],
    cuts: &mut Vec<Cut>,
    axis: usize,
    at: Q,
    boxes: &[[[Q; 2]; 2]],
) -> Result<(), &'static str> {
    let other = 1 - axis;
    let span: [Q; 2] = [
        boxes.iter().map(|b| b[other][0].clone()).min().unwrap(),
        boxes.iter().map(|b| b[other][1].clone()).max().unwrap(),
    ];
    // Candidate seeds along the line, middle first; the first one inside
    // the material whose two rays both end on a contour or an earlier cut.
    let outline: Vec<[f64; 2]> = contours[0]
        .pieces
        .iter()
        .flat_map(|p| samples(&p.controls, 32))
        .collect();
    let holes: Vec<Vec<[f64; 2]>> = contours[1..]
        .iter()
        .map(|c| {
            c.pieces
                .iter()
                .flat_map(|p| samples(&p.controls, 32))
                .collect()
        })
        .collect();
    let mut placed = false;
    for (n, d) in [
        (1, 2),
        (3, 8),
        (5, 8),
        (1, 4),
        (3, 4),
        (1, 8),
        (7, 8),
        (1, 16),
        (15, 16),
    ] {
        let f = Q::new(n.into(), d.into());
        let middle = &span[0] + (&span[1] - &span[0]) * f;
        let mut seed: P = [Q::zero(), Q::zero()];
        seed[axis] = at.clone();
        seed[other] = middle;
        let probe = float_point(&seed);
        if !inside(&outline, probe) || holes.iter().any(|h| inside(h, probe)) {
            continue;
        }
        let mut found = Vec::new();
        let mut direction: P = [Q::zero(), Q::zero()];
        for sign in [1, -1] {
            direction[other] = Q::from_integer(sign.into());
            if let Some((cut, _)) = cast(contours, cuts, &seed, &direction) {
                found.push(cut);
            }
        }
        if found.len() == 2 {
            cuts.extend(found);
            placed = true;
            break;
        }
    }
    if !placed {
        return Err("section_patches_separation_refused");
    }
    Ok(())
}

/// Rounded corners of holes: curved pieces between two straight pieces, or
/// treated corner profiles (explicit lineage: a chamfer is straight), split
/// at their exact middle. Returns the middles (vertices whose ring cut
/// cone is that of the adjacent straight edges) and the contact points
/// (ends of the rounded corners, never ring cut targets: the corner is its
/// middle).
fn split_rounded_hole_corners(
    contours: &mut [Contour],
) -> (std::collections::BTreeSet<P>, std::collections::BTreeSet<P>) {
    let straight = |controls: &[H]| -> bool {
        let points: Vec<P> = controls.iter().map(affine).collect();
        let (a, b) = (&points[0], &points[points.len() - 1]);
        points
            .iter()
            .all(|p| (&b[0] - &a[0]) * (&p[1] - &a[1]) == (&b[1] - &a[1]) * (&p[0] - &a[0]))
    };
    let half = Q::new(1.into(), 2.into());
    let mut middles = std::collections::BTreeSet::new();
    let mut contacts = std::collections::BTreeSet::new();
    for c in 1..contours.len() {
        let mut k = 0;
        while k < contours[c].pieces.len() {
            let m = contours[c].pieces.len();
            let piece = &contours[c].pieces[k];
            let curved = !straight(&piece.controls);
            let profile = piece.corner_profile;
            let rounded = (curved || profile)
                && m >= 3
                && straight(&contours[c].pieces[(k + m - 1) % m].controls)
                && straight(&contours[c].pieces[(k + 1) % m].controls);
            if rounded {
                let piece = &contours[c].pieces[k].controls;
                contacts.insert(affine(&piece[0]));
                contacts.insert(affine(piece.last().unwrap()));
                middles.insert(split_piece(&mut contours[c], k, &half));
                k += 2;
            } else {
                k += 1;
            }
        }
    }
    (middles, contacts)
}

/// Split every convex curved piece of the outline (control polygon turning
/// with the outline orientation) at its exact middle.
fn split_convex_arcs(contours: &mut [Contour]) {
    let orientation = contours[0].orientation();
    let half = Q::new(1.into(), 2.into());
    let mut k = 0;
    while k < contours[0].pieces.len() {
        let points: Vec<P> = contours[0].pieces[k].controls.iter().map(affine).collect();
        let convex = points.len() > 2
            && points.windows(3).all(|w| {
                let u = [&w[1][0] - &w[0][0], &w[1][1] - &w[0][1]];
                let v = [&w[2][0] - &w[1][0], &w[2][1] - &w[1][1]];
                let cross = &u[0] * &v[1] - &u[1] * &v[0];
                if orientation > 0.0 {
                    cross > Q::zero()
                } else {
                    cross < Q::zero()
                }
            });
        if convex {
            split_piece(&mut contours[0], k, &half);
            k += 2;
        } else {
            k += 1;
        }
    }
}

/// The first cut option that ends on the outline or a cut, not on a hole (a
/// cut to a hole would join it to the outline and leave a face running along
/// that cut twice; holes get their own ring cuts); otherwise the first
/// option wherever it ends.
fn place_reentrant_cut(
    contours: &mut [Contour],
    cuts: &mut Vec<Cut>,
    options: &[(P, P)],
) -> Result<(), &'static str> {
    for (o, d) in options {
        let (mut trial_contours, mut trial_cuts) = (contours.to_vec(), cuts.clone());
        if let Some((cut, arrived)) = cast(&mut trial_contours, &mut trial_cuts, o, d) {
            if arrived.is_none_or(|c| c == 0) {
                trial_cuts.push(cut);
                contours.clone_from_slice(&trial_contours);
                *cuts = trial_cuts;
                return Ok(());
            }
        }
    }
    let (o, d) = &options[0];
    let (cut, _) = cast(contours, cuts, o, d).ok_or("section_patches_reentrant_cut_refused")?;
    cuts.push(cut);
    Ok(())
}

// The normalized sum needs only a rational ratio of lengths.
fn bisector(u: &P, v: &P) -> Option<P> {
    let sq = |d: &P| dot(d, d);
    let b = sq(v);
    if b.is_zero() {
        return None;
    }
    let ratio = crate::exact::polynomial::rational_sqrt(&(sq(u) / b))?;
    let d: P = [0, 1].map(|i| &u[i] + &ratio * &v[i]);
    (!sq(&d).is_zero()).then_some(d)
}

// Work in the frame of the first oblique straight hole edge or its
// mirror direction. Only the partition changes. Transform homogeneous
// numerators linearly and undo the similarity on every split and cut.
fn framed_ring(
    contours: &mut [Contour],
    mirror: bool,
    junctions: bool,
    placement: Placement,
) -> Result<(Vec<Cut>, std::collections::BTreeSet<P>), &'static str> {
    let [a, b] = contours
        .iter()
        .skip(1)
        .flat_map(|c| &c.pieces)
        .find_map(|p| {
            if p.controls.len() != 2 {
                return None;
            }
            let [x, y] =
                crate::exact::planar::sub(&affine(&p.controls[1]), &affine(&p.controls[0]));
            if x.is_zero() || y.is_zero() {
                return None;
            }
            use num_traits::Signed;
            let (x, y) = (x.abs(), y.abs());
            Some(if x >= y { [x, y] } else { [y, x] })
        })
        .ok_or("section_patches_no_oblique_hole")?;
    let b = if mirror { -b } else { b };
    let norm = &a * &a + &b * &b;
    let map = |x: &Q, y: &Q, inverse: bool| -> P {
        if inverse {
            [(&a * x - &b * y) / &norm, (&b * x + &a * y) / &norm]
        } else {
            [&a * x + &b * y, &a * y - &b * x]
        }
    };
    let transform = |cs: &mut [Contour], inverse| {
        for h in cs
            .iter_mut()
            .flat_map(|c| &mut c.pieces)
            .flat_map(|p| &mut p.controls)
        {
            [h[0], h[1]] = map(&h[0], &h[1], inverse);
        }
    };
    transform(contours, false);
    let (mut cuts, designated) =
        ring_cuts(contours, false, junctions, false, false, None, placement)?;
    transform(contours, true);
    let undo = |p: &P| map(&p[0], &p[1], true);
    for c in &mut cuts {
        c.from = undo(&c.from);
        c.to = undo(&c.to);
    }
    Ok((cuts, designated.iter().map(undo).collect()))
}

#[derive(Clone, Copy, PartialEq)]
pub(crate) enum Placement {
    Rays,
    Chords,
    Projected,
    Diagonal,
}

/// Ring cuts: holes separated first, then four cuts per face with a hole,
/// from the face's four best corners to the hole (preferably to a hole
/// vertex in that direction, else to the exact point towards the hole's
/// centre). Returns the cuts and the designated patch corners.
/// `from_hole`: cast the four ring cuts outward from four hole points
/// spread around the hole (preferably vertices) instead of inward from four
/// face corners.
/// `junctions`: cut junctions on the face boundary are also ring corner
/// candidates.
/// `reversed_arcs`: concave outline arcs are cut from their start first.
pub(crate) fn ring_cuts(
    contours: &mut [Contour],
    from_hole: bool,
    junctions: bool,
    reversed_arcs: bool,
    dyadic: bool,
    reverse_parity: Option<CornerPlan>,
    placement: Placement,
) -> Result<(Vec<Cut>, std::collections::BTreeSet<P>), &'static str> {
    if let Some(CornerPlan::Frame(mirror)) = reverse_parity {
        return framed_ring(contours, mirror, junctions, placement);
    }
    // With no hole, casting outward from a hole duplicates an earlier
    // layout. Use that attempt to keep a curved quadrilateral intact.
    // In particular a concave side need not be a reentrant corner.
    // The usual Coons map, orientation and cell checks still apply.
    if from_hole
        && dyadic
        && reversed_arcs
        && reverse_parity.is_none()
        && contours.len() == 1
        && contours[0].pieces.len() == 4
        && contours[0]
            .pieces
            .iter()
            .any(|side| side.controls.len() > 2)
    {
        return Ok((Vec::new(), Default::default()));
    }
    let mut cuts = Vec::new();
    // Reentrant outline corners first: they make every face star-shaped
    // enough for its ring.
    // A reentrant corner is cut along one of its two edges (incoming edge
    // prolonged, outgoing edge prolonged backwards).
    // A corner already reached by a cut inside the cone of its prolonged
    // edges (both resulting angles at most pi) needs no cut of its own.
    let corners = reentrant_corner_edges(contours);
    if matches!(reverse_parity, Some(CornerPlan::Alternate(_))) && corners.len() < 2 {
        return Err("section_patches_no_alternative_corner");
    }
    for (index, (o, u, v)) in corners.into_iter().enumerate() {
        let back: P = [-v[0].clone(), -v[1].clone()];

        let reached = cuts.iter().any(|c: &Cut| {
            let other = if c.from == o {
                &c.to
            } else if c.to == o {
                &c.from
            } else {
                return false;
            };
            let d: P = [&other[0] - &o[0], &other[1] - &o[1]];
            let s = cross(&u, &back);
            let (a, b) = (cross(&u, &d), cross(&d, &back));
            if s.is_zero() {
                return false;
            }
            let same = |x: &Q| x.is_zero() || (x > &Q::zero()) == (s > Q::zero());
            same(&a) && same(&b)
        });
        if reached {
            continue;
        }
        if reverse_parity == Some(CornerPlan::Bisect) {
            let d = bisector(&u, &back).ok_or("section_patches_nonrational_bisector")?;
            place_reentrant_cut(contours, &mut cuts, &[(o, d)])?;
            continue;
        }
        let options = if reverse_parity == Some(CornerPlan::Alternate(index % 2)) {
            [(o.clone(), back), (o, u)]
        } else {
            [(o.clone(), u), (o, back)]
        };
        place_reentrant_cut(contours, &mut cuts, &options)?;
    }
    // Concave arcs of the outline are rounded reentrant corners, cut the
    // same way.
    for mut options in concave_arcs(contours) {
        if reversed_arcs {
            options.reverse();
        }
        place_reentrant_cut(contours, &mut cuts, &options)?;
    }
    finish_ring(
        contours,
        cuts,
        from_hole,
        junctions,
        dyadic,
        reverse_parity,
        placement,
    )
}

pub(crate) fn finish_ring(
    contours: &mut [Contour],
    mut cuts: Vec<Cut>,
    from_hole: bool,
    junctions: bool,
    dyadic: bool,
    reverse_parity: Option<CornerPlan>,
    placement: Placement,
) -> Result<(Vec<Cut>, std::collections::BTreeSet<P>), &'static str> {
    // Convex arcs of the outline are rounded convex corners: split at their
    // exact middle, which becomes a corner candidate (turns are measured on
    // chords below).
    split_convex_arcs(contours);
    let (rounded, contacts) = split_rounded_hole_corners(contours);
    separate(
        contours,
        &mut cuts,
        (1..contours.len()).collect(),
        placement,
    )?;
    let arrangement = super::faces::arrangement(contours, &cuts);
    let faces = super::faces::faces(&arrangement);
    let polylines: Vec<Vec<[f64; 2]>> = contours
        .iter()
        .map(|c| {
            c.pieces
                .iter()
                .flat_map(|p| samples(&p.controls, 32))
                .collect()
        })
        .collect();
    let mut designated = std::collections::BTreeSet::new();
    let mut plans = Vec::new();
    for face in &faces {
        let outline: Vec<[f64; 2]> = face
            .sides
            .iter()
            .flat_map(|(c, _)| samples(c, 16))
            .collect();
        if !inside(&polylines[0], face.probe) {
            continue;
        }
        // The hole of this face: a contour whose interior point lies inside
        // the face outline.
        let Some(hole) = (1..contours.len()).find(|&c| {
            let b = bounds(&contours[c]);
            let centre = [(b[0][0] + b[0][1]) / 2.0, (b[1][0] + b[1][1]) / 2.0];
            inside(&outline, centre) && !inside(&polylines[c], face.probe)
        }) else {
            continue;
        };
        // Four best face corners (largest left turns).
        let n = face.sides.len();
        // The same side may participate in O(n^3) different corner sets.
        // Project each endpoint once. Keep the two chord ends separate, as
        // well as the original order of candidate comparisons and sums.
        let nodes: Vec<_> = face.sides.iter().map(|(c, _)| affine(&c[0])).collect();
        let points: Vec<_> = nodes.iter().map(float_point).collect();
        // Turn between the chords of the two pieces meeting at a node: a
        // rounded corner split at its middle keeps its turn there.
        let turns: Vec<_> = (0..n)
            .map(|i| {
                let a = points[(i + n - 1) % n];
                let c = float_point(&affine(face.sides[i].0.last().unwrap()));
                turning(a, points[i], c)
            })
            .collect();
        let turn = |i: usize| turns[i];
        let b = bounds(&contours[hole]);
        let centre = [(b[0][0] + b[0][1]) / 2.0, (b[1][0] + b[1][1]) / 2.0];
        // Four face corners spread around the hole: among the convex
        // corners, the quadruple maximizing the smallest angular gap seen
        // from the hole centre (ties: larger total turn).
        // Candidates: convex corners, and junctions where a cut meets the
        // face boundary (flat for this face, but a node of its neighbour).
        let junction = |i: usize| {
            let prev = &face.sides[(i + n - 1) % n].1;
            let next = &face.sides[i].1;
            matches!(prev, super::faces::Origin::Cut) != matches!(next, super::faces::Origin::Cut)
                || (matches!(prev, super::faces::Origin::Cut)
                    && matches!(next, super::faces::Origin::Cut))
        };
        // A ring corner must see the hole from inside its face: a small step
        // from it towards the hole centre stays in the face.
        let scale = (b[0][1] - b[0][0]).max(b[1][1] - b[1][0]);
        let enters = |i: usize| {
            let p = points[i];
            let d = [centre[0] - p[0], centre[1] - p[1]];
            let l = d[0].hypot(d[1]);
            let step = 1e-3 * scale;
            l > 0.0 && inside(&outline, [p[0] + d[0] / l * step, p[1] + d[1] / l * step])
        };
        // Preference: convex corners (and junctions); condition for every
        // candidate, fallback included: it sees the hole from its face.
        let mut convex: Vec<usize> = (0..n)
            .filter(|&i| (turn(i) > 1e-9 || (junctions && junction(i))) && enters(i))
            .collect();
        if convex.len() < 4 {
            let mut order: Vec<usize> = (0..n).filter(|&i| enters(i)).collect();
            order.sort_by(|&a, &b| turn(b).partial_cmp(&turn(a)).unwrap().then(a.cmp(&b)));
            convex = order.into_iter().take(4).collect();
        }
        if convex.len() < 4 {
            return Err("section_patches_ring_corners_cannot_see_hole");
        }
        let bearings: Vec<_> = points
            .iter()
            .map(|p| (p[1] - centre[1]).atan2(p[0] - centre[0]))
            .collect();
        let mut best: Option<(f64, f64, [usize; 4])> = None;
        let k = convex.len();
        for a in 0..k {
            for b in a + 1..k {
                for c in b + 1..k {
                    for d in c + 1..k {
                        let set = [convex[a], convex[b], convex[c], convex[d]];
                        let mut angles = set.map(|i| bearings[i]);
                        angles.sort_by(|x, y| x.partial_cmp(y).unwrap());
                        let gap = (0..4)
                            .map(|j| {
                                let next = if j == 3 {
                                    angles[0] + std::f64::consts::TAU
                                } else {
                                    angles[j + 1]
                                };
                                next - angles[j]
                            })
                            .fold(f64::INFINITY, f64::min);
                        let total: f64 = set.iter().map(|&i| turn(i)).sum();
                        if best.as_ref().is_none_or(|(g, t, _)| {
                            gap > g + 1e-9 || (gap > g - 1e-9 && total > *t)
                        }) {
                            best = Some((gap, total, set));
                        }
                    }
                }
            }
        }
        let mut corners: Vec<usize> = best.ok_or("section_patches_corners")?.2.to_vec();
        corners.sort();
        plans.push((
            hole,
            corners
                .into_iter()
                .map(|i| nodes[i].clone())
                .collect::<Vec<P>>(),
            centre,
        ));
    }
    if from_hole {
        for (hole, _, centre) in plans {
            outward_ring(
                contours,
                &mut cuts,
                &mut designated,
                hole,
                centre,
                &contacts,
                matches!(
                    reverse_parity,
                    Some(CornerPlan::Bisect | CornerPlan::HoleBisect)
                ),
            )?;
        }
        return Ok((cuts, designated));
    }
    for (hole, corners, centre) in plans {
        for o in corners {
            let of = float_point(&o);
            let towards = [centre[0] - of[0], centre[1] - of[1]];
            let norm = towards[0].hypot(towards[1]);
            // Hole vertices in that direction, closest angle first; a vertex
            // qualifies only if the cut arrives inside the cone of the
            // prolonged hole edges there, so that both material angles at
            // the vertex stay below pi in the two ring patches.
            let pieces = &contours[hole].pieces;
            let m = pieces.len();
            let admissible = |k: usize| -> bool {
                if contacts.contains(&affine(&pieces[k].controls[0])) {
                    return false;
                }
                let v = float_point(&affine(&pieces[k].controls[0]));
                let next = float_point(&affine(&pieces[k].controls[1]));
                let prev_piece = &pieces[(k + m - 1) % m].controls;
                let prev = float_point(&affine(&prev_piece[prev_piece.len() - 2]));
                // At the middle of a rounded corner: the directions of the
                // straight edges on both sides of the corner (the cone of the
                // sharp corner it rounds).
                let (next, prev) = if rounded.contains(&affine(&pieces[k].controls[0])) {
                    let after = &pieces[(k + 1) % m].controls;
                    let before = &pieces[(k + m - 2) % m].controls;
                    let (a0, a1) = (
                        float_point(&affine(&after[0])),
                        float_point(&affine(after.last().unwrap())),
                    );
                    let (b0, b1) = (
                        float_point(&affine(&before[0])),
                        float_point(&affine(before.last().unwrap())),
                    );
                    (
                        [v[0] + a1[0] - a0[0], v[1] + a1[1] - a0[1]],
                        [v[0] + b0[0] - b1[0], v[1] + b0[1] - b1[1]],
                    )
                } else {
                    (next, prev)
                };
                let a = [v[0] - next[0], v[1] - next[1]]; // prolonged edges
                let b = [v[0] - prev[0], v[1] - prev[1]];
                let c = [of[0] - v[0], of[1] - v[1]];
                let cr = |x: [f64; 2], y: [f64; 2]| x[0] * y[1] - x[1] * y[0];
                let ab = cr(a, b);
                let norm = |x: [f64; 2]| x[0].hypot(x[1]);
                if ab.abs() <= 1e-9 * norm(a) * norm(b) {
                    // Smooth joint: any clearly transversal cut splits the
                    // straight angle into two angles below pi.
                    return (cr(a, c) / (norm(a) * norm(c))).abs() > TANGENTIAL;
                }
                cr(a, c) * ab > 0.0 && cr(c, b) * ab > 0.0
            };
            let mut vertices: Vec<(f64, P)> = (0..m)
                .filter(|&k| admissible(k))
                .map(|k| affine(&pieces[k].controls[0]))
                .map(|v| {
                    let vf = float_point(&v);
                    let d = [vf[0] - of[0], vf[1] - of[1]];
                    let cos = (d[0] * towards[0] + d[1] * towards[1]) / (d[0].hypot(d[1]) * norm);
                    (cos, v)
                })
                .collect();
            vertices.sort_by(|a, b| b.0.partial_cmp(&a.0).unwrap());
            let mut done = false;
            for (cos, v) in vertices.into_iter().take(3) {
                if cos < 0.8 {
                    break;
                }
                let d: P = [&v[0] - &o[0], &v[1] - &o[1]];
                let df = float_point(&d);
                let Some((s, Hit::Piece { contour, .. })) = first_hit(contours, &cuts, of, df)
                else {
                    continue;
                };
                if contour == hole && (s - 1.0).abs() < 1e-9 {
                    designated.insert(o.clone());
                    designated.insert(v.clone());
                    cuts.push(Cut {
                        from: o.clone(),
                        to: v,
                    });
                    done = true;
                    break;
                }
            }
            if !done && dyadic {
                // Arrive at a short dyadic parameter of the hole piece met
                // towards the centre (small exact denominators), when that
                // point is seen directly from the corner.
                if let Some((_, Hit::Piece { contour, piece, t })) =
                    first_hit(contours, &cuts, of, [towards[0] / norm, towards[1] / norm])
                {
                    let lo = (t - 0.02).max(0.02);
                    let hi = (t + 0.02).min(0.98);
                    let dyadic = (contour == hole && lo < hi)
                        .then(|| crate::section_patches::coons::dyadic_between(lo, hi))
                        .flatten();
                    if let Some(u) = dyadic {
                        let controls = &contours[hole].pieces[piece].controls;
                        let target = affine(&crate::exact::bezier::evaluate(controls, &u));
                        let tf = float_point(&target);
                        let df = [tf[0] - of[0], tf[1] - of[1]];
                        let seen = matches!(
                            first_hit(contours, &cuts, of, df),
                            Some((s, Hit::Piece { contour: c, .. })) if c == hole && (s - 1.0).abs() < 1e-9
                        );
                        if seen {
                            let node = split_piece(&mut contours[hole], piece, &u);
                            designated.insert(o.clone());
                            designated.insert(node.clone());
                            cuts.push(Cut {
                                from: o.clone(),
                                to: node,
                            });
                            done = true;
                        }
                    }
                }
            }
            if !done {
                // A small integer direction close to the hole centre direction.
                let d: P = [0, 1].map(|k| {
                    Q::from_integer(
                        ((towards[k] / norm) * 1024.0)
                            .round()
                            .to_string()
                            .parse::<i64>()
                            .unwrap_or(0)
                            .into(),
                    )
                });
                let (cut, arrived) =
                    cast(contours, &mut cuts, &o, &d).ok_or("section_patches_ring_cut_refused")?;
                if arrived != Some(hole) {
                    return Err("section_patches_ring_cut_misses_hole");
                }
                designated.insert(cut.from.clone());
                designated.insert(cut.to.clone());
                cuts.push(cut);
            }
        }
    }
    Ok((cuts, designated))
}

/// Halve the contour piece joining `ends` (in either direction).
pub(crate) fn split_contour_piece(
    contour: &mut Contour,
    ends: &[P; 2],
) -> Result<(), &'static str> {
    let k = contour
        .pieces
        .iter()
        .position(|p| {
            let (a, b) = (affine(&p.controls[0]), affine(p.controls.last().unwrap()));
            (a == ends[0] && b == ends[1]) || (a == ends[1] && b == ends[0])
        })
        .ok_or("section_patches_piece_not_found")?;
    split_piece(contour, k, &Q::new(1.into(), 2.into()));
    Ok(())
}

/// Four ring cuts cast outward from hole points spread around the hole:
/// vertices (or joints) maximizing the smallest angular gap seen from the
/// hole centre, each cast along the direction from the centre to it, up to
/// the first contour or cut.
fn outward_ring(
    contours: &mut [Contour],
    cuts: &mut Vec<Cut>,
    designated: &mut std::collections::BTreeSet<P>,
    hole: usize,
    centre: [f64; 2],
    contacts: &std::collections::BTreeSet<P>,
    exact_rays: bool,
) -> Result<(), &'static str> {
    // A hole of fewer than four pieces: halve its longest piece (exact
    // dyadic midpoint) until four points exist.
    while contours[hole].pieces.len() < 4 {
        let k = (0..contours[hole].pieces.len())
            .max_by(|&a, &b| {
                let l = |k: usize| {
                    crate::section_patches::coons::length(&contours[hole].pieces[k].controls)
                };
                l(a).partial_cmp(&l(b)).unwrap().then(b.cmp(&a))
            })
            .ok_or("section_patches_empty_hole")?;
        split_piece(&mut contours[hole], k, &Q::new(1.into(), 2.into()));
    }
    // Contact points of rounded corners are never ring cut ends (common
    // condition of every ring variant).
    let points: Vec<P> = contours[hole]
        .pieces
        .iter()
        .map(|p| affine(&p.controls[0]))
        .filter(|p| !contacts.contains(p))
        .collect();
    let angle = |p: &P| {
        let f = float_point(p);
        (f[1] - centre[1]).atan2(f[0] - centre[0])
    };
    let k = points.len();
    if k < 4 {
        return Err("section_patches_hole_needs_four_points");
    }
    let mut best: Option<(f64, [usize; 4])> = None;
    for a in 0..k {
        for b in a + 1..k {
            for c in b + 1..k {
                for d in c + 1..k {
                    let set = [a, b, c, d];
                    let mut angles: Vec<f64> = set.iter().map(|&i| angle(&points[i])).collect();
                    angles.sort_by(|x, y| x.partial_cmp(y).unwrap());
                    let gap = (0..4)
                        .map(|j| {
                            let next = if j == 3 {
                                angles[0] + std::f64::consts::TAU
                            } else {
                                angles[j + 1]
                            };
                            next - angles[j]
                        })
                        .fold(f64::INFINITY, f64::min);
                    if best.as_ref().is_none_or(|(g, _)| gap > g + 1e-9) {
                        best = Some((gap, set));
                    }
                }
            }
        }
    }
    let (_, set) = best.ok_or("section_patches_corners")?;
    for i in set {
        let v = points[i].clone();
        let f = float_point(&v);
        let out = [f[0] - centre[0], f[1] - centre[1]];
        let norm = out[0].hypot(out[1]);
        let d: P =
            [0, 1].map(|k| Q::from_integer((((out[k] / norm) * 1024.0).round() as i64).into()));
        let d = if exact_rays
            && points.len() == 4
            && contours[hole].pieces.iter().all(|p| p.controls.len() == 2)
        {
            let away = |j: usize| [0, 1].map(|a| &v[a] - &points[j % 4][a]);
            bisector(&away(i + 1), &away(i + 3)).ok_or("section_patches_nonrational_bisector")?
        } else {
            d
        };
        let (cut, arrived) =
            cast(contours, cuts, &v, &d).ok_or("section_patches_ring_cut_refused")?;
        if arrived == Some(hole) {
            return Err("section_patches_ring_cut_reenters_hole");
        }
        designated.insert(cut.from.clone());
        designated.insert(cut.to.clone());
        cuts.push(cut);
    }
    Ok(())
}
