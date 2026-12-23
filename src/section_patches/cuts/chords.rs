//! Candidate separation on straight walls. The current stock can already
//! consist of several chambers, even with no cut yet aimed at a hole.
use super::{affine, split_crossings, split_piece, Contour, Cut, P, Q};
use crate::exact::planar;
use crate::section_patches::faces;
use std::collections::BTreeSet;

fn polygon(c: &Contour) -> Vec<P> {
    c.pieces.iter().map(|p| affine(&p.controls[0])).collect()
}

/// Count pairs still sharing a chamber. Use only the outline and installed
/// cuts, not the disconnected cycles of the unconnected holes. A missing or
/// ambiguous owner is not a successful separation.
fn unresolved(contours: &[Contour], cuts: &[Cut], groups: [&[usize]; 2]) -> Option<usize> {
    let arr = faces::arrangement(&contours[..1], cuts);
    let mut owners = BTreeSet::new();
    let mut pairs = 0;
    for face in faces::faces(&arr) {
        if !arr.is_simple(&face) {
            return None;
        }
        let loop_: Vec<_> = face.sides.iter().map(|(c, _)| affine(&c[0])).collect();
        let mut counts = [0, 0];
        for (k, side) in groups.iter().enumerate() {
            for &i in *side {
                let p = affine(&contours[i].pieces[0].controls[0]);
                if planar::inside(&loop_, &p) {
                    if !owners.insert(i) {
                        return None;
                    }
                    counts[k] += 1;
                }
            }
        }
        pairs += counts[0] * counts[1];
    }
    (owners.len() == groups[0].len() + groups[1].len()).then_some(pairs)
}

pub(crate) fn install(outline: &mut Contour, point: &P) {
    for (i, p) in outline.pieces.iter().enumerate() {
        let [a, b] = [0, 1].map(|j| affine(&p.controls[j]));
        if point == &a || point == &b {
            return;
        }
        if planar::on_segment(&a, &b, point) {
            let axis = usize::from(a[0] == b[0]);
            let t = (&point[axis] - &a[axis]) / (&b[axis] - &a[axis]);
            split_piece(outline, i, &t);
            return;
        }
    }
}

/// Consecutive hits delimit open intervals with constant material membership.
/// Skip coincident walls and already installed segments, never a tolerance.
fn intervals(loops: &[Vec<P>], cuts: &[Cut], axis: usize, at: &Q) -> Vec<Cut> {
    let mut out = vec![];
    let mut hits = BTreeSet::new();
    let mut hit = |a: &P, b: &P| {
        if &a[axis] == at {
            hits.insert(a.clone());
        }
        if &b[axis] == at {
            hits.insert(b.clone());
        }
        if (&a[axis] < at && at < &b[axis]) || (&b[axis] < at && at < &a[axis]) {
            hits.insert(planar::lerp(
                a,
                b,
                &((at - &a[axis]) / (&b[axis] - &a[axis])),
            ));
        }
    };
    for l in loops {
        for (a, b) in l.iter().zip(l.iter().cycle().skip(1)) {
            hit(a, b);
        }
    }
    for c in cuts.iter() {
        hit(&c.from, &c.to);
    }
    let half = Q::new(1.into(), 2.into());
    for w in hits.into_iter().collect::<Vec<_>>().windows(2) {
        let mid = planar::lerp(&w[0], &w[1], &half);
        if !planar::inside(&loops[0], &mid)
            || loops[1..].iter().any(|ring| planar::inside(ring, &mid))
            || loops.iter().any(|ring| {
                ring.iter()
                    .zip(ring.iter().cycle().skip(1))
                    .any(|(a, b)| planar::on_segment(a, b, &mid))
            })
            || cuts
                .iter()
                .any(|c| planar::on_segment(&c.from, &c.to, &mid))
        {
            continue;
        }
        out.push(Cut {
            from: w[0].clone(),
            to: w[1].clone(),
        });
    }
    out
}

pub(crate) fn orthogonal(ring: &[P]) -> bool {
    ring.iter()
        .zip(ring.iter().cycle().skip(1))
        .all(|(a, b)| a[0] == b[0] || a[1] == b[1])
}

pub(crate) fn reentrant(ring: &[P]) -> bool {
    let area = planar::signed_area(ring);
    let n = ring.len();
    ring.iter().enumerate().any(|(i, a)| {
        planar::orient(a, &ring[(i + 1) % n], &ring[(i + 2) % n]) * &area
            < Q::from_integer(0.into())
    })
}

/// The two one-axis coarsenings of the orthogonal footprint. Extend a
/// wall only through material up to the next physical hit. In particular
/// do not split a separate corridor just because it has the same abscissa.
/// Use this extra proposal for nonconvex openings, not as a second closer.
pub(crate) fn extensions(contours: &[Contour]) -> Option<[Vec<Cut>; 2]> {
    let loops: Vec<_> = contours.iter().map(polygon).collect();
    if !loops.iter().all(|l| orthogonal(l)) || !loops.iter().skip(1).any(|l| reentrant(l)) {
        return None;
    }
    let sites: BTreeSet<_> = loops.iter().flatten().collect();
    Some(std::array::from_fn(|axis| extend(&loops, &sites, axis)))
}

/// Only actual opening corners act as seeds inside an isolated chamber.
/// A separator or a T junction is an obstacle, never a new design wall.
pub(crate) fn chamber(boundary: Vec<P>, ring: &[P], axis: usize) -> Vec<Cut> {
    extend(&[boundary, ring.to_vec()], &ring.iter().collect(), axis)
}

fn extend(loops: &[Vec<P>], sites: &BTreeSet<&P>, axis: usize) -> Vec<Cut> {
    let levels: BTreeSet<_> = sites.iter().map(|p| &p[axis]).collect();
    levels
        .into_iter()
        .flat_map(|at| intervals(loops, &[], axis, at))
        .filter(|cut| sites.contains(&cut.from) || sites.contains(&cut.to))
        .collect()
}

pub(super) fn separate(
    contours: &mut [Contour],
    cuts: &mut Vec<Cut>,
    axis: usize,
    at: &Q,
    groups: [&[usize]; 2],
) -> Option<()> {
    if contours
        .iter()
        .flat_map(|c| &c.pieces)
        .any(|p| p.controls.len() != 2 || p.controls[0][2] != p.controls[1][2])
    {
        return None;
    }
    let mut remaining = unresolved(contours, cuts, groups)?;
    if remaining == 0 {
        return Some(());
    }
    let loops: Vec<_> = contours.iter().map(polygon).collect();
    for segment in intervals(&loops, cuts, axis, at) {
        let mut trial = contours.to_vec();
        for p in [&segment.from, &segment.to] {
            install(&mut trial[0], p);
        }
        let mut lines = cuts.clone();
        lines.push(segment);
        let lines = split_crossings(&lines);
        if let Some(after) = unresolved(&trial, &lines, groups).filter(|n| *n < remaining) {
            contours.clone_from_slice(&trial);
            *cuts = lines;
            remaining = after;
            if after == 0 {
                return Some(());
            }
        }
    }
    None
}
