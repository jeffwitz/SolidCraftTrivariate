//! Candidate positions only. Slide one existing automatic split strictly
//! inside its own authored line segment. Never move a physical vertex,
//! change its owning wall, move through a sibling or change incidence.
use super::*;
use crate::exact::planar::{cross2, dot, on_segment, sub};
use num_traits::Signed;

pub(super) const GRID: usize = 12;

/// Lower is better. Use both neighboring edge lengths and every incident
/// cut. This local score is not a map certificate or a ranking of bodies.
fn merit(a: &P, b: &P, links: &[P], site: &P) -> Option<Q> {
    let mut peak = Q::zero();
    for p in [a, b] {
        let u = sub(p, site);
        for v in links.iter().map(|q| sub(q, site)) {
            let area = cross2(&u, &v).abs();
            if area.is_zero() {
                return None;
            }
            peak = peak.max((dot(&u, &u) + dot(&v, &v)) / area);
        }
    }
    Some(peak)
}

/// Return a bounded, canonical ordering of displacements, most distorted
/// local junction first. Include the joint proposal even after a success.
pub(super) fn candidates(raw: &[Contour], seed: &ArrangementInput) -> Vec<ArrangementInput> {
    let mut sites = vec![];
    for (l, c) in seed.contours.iter().enumerate() {
        for (i, p) in c.pieces.iter().enumerate() {
            let prev = &c.pieces[(i + c.pieces.len() - 1) % c.pieces.len()];
            if p.entity != prev.entity
                || p.controls.len() != 2
                || prev.controls.len() != 2
                || p.source.is_some()
                || prev.source.is_some()
                || p.corner_profile
                || prev.corner_profile
            {
                continue;
            }
            let site = affine(&p.controls[0]);
            let Some(wall) = raw[l].pieces.iter().find(|e| {
                e.entity == p.entity
                    && e.controls.len() == 2
                    && on_segment(&affine(&e.controls[0]), &affine(&e.controls[1]), &site)
            }) else {
                continue;
            };
            let [from, to] = [0, 1].map(|j| affine(&wall.controls[j]));
            if site == from || site == to {
                continue;
            }
            let a = affine(&prev.controls[0]);
            let b = affine(&p.controls[1]);
            let links: Vec<_> = seed
                .cuts
                .iter()
                .filter_map(|e| {
                    if e.from == site {
                        Some(e.to.clone())
                    } else if e.to == site {
                        Some(e.from.clone())
                    } else {
                        None
                    }
                })
                .collect();
            if links.is_empty() {
                continue;
            }
            let Some(was) = merit(&a, &b, &links, &site) else {
                continue;
            };
            let mut options = vec![];
            for k in 2..=GRID - 2 {
                let point = planar::lerp(&from, &to, &Q::new(k.into(), GRID.into()));
                if point == a || point == b || !on_segment(&a, &b, &point) {
                    continue;
                }
                if let Some(q) = merit(&a, &b, &links, &point) {
                    options.push((q, k, point));
                }
            }
            options.sort();
            if let Some((_, _, choice)) = options.into_iter().find(|(_, _, x)| x != &site) {
                sites.push((std::cmp::Reverse(was), l, i, site, choice));
            }
        }
    }
    sites.sort();
    let mut all = seed.clone();
    let mut out: Vec<_> = even_stock(raw, seed).into_iter().collect();
    for (_, l, i, site, point) in sites {
        let mut single = seed.clone();
        move_site(&mut single, l, i, &site, &point);
        out.push(single);
        move_site(&mut all, l, i, &site, &point);
    }
    if out.len() > 1 && ordered(&all) {
        out.insert(0, all);
    }
    out
}

fn move_site(layout: &mut ArrangementInput, l: usize, i: usize, old: &P, new: &P) {
    let pieces = &mut layout.contours[l].pieces;
    let prev = (i + pieces.len() - 1) % pieces.len();
    let start = homogeneous(new);
    pieces[prev].controls[1] = start.clone();
    pieces[i].controls[0] = start;
    for cut in &mut layout.cuts {
        for p in [&mut cut.from, &mut cut.to] {
            if p == old {
                *p = new.clone();
            }
        }
    }
    if layout.designated.remove(old) {
        layout.designated.insert(new.clone());
    }
}

fn ordered(layout: &ArrangementInput) -> bool {
    layout.contours.iter().all(|c| {
        (0..c.pieces.len()).all(|i| {
            let p = &c.pieces[i];
            let prev = &c.pieces[(i + c.pieces.len() - 1) % c.pieces.len()];
            p.entity != prev.entity || p.source.is_some() || prev.source.is_some() || {
                let a = affine(&prev.controls[0]);
                let mid = affine(&p.controls[0]);
                let b = affine(&p.controls[1]);
                mid != a && mid != b && on_segment(&a, &b, &mid)
            }
        })
    })
}

fn even_stock(raw: &[Contour], seed: &ArrangementInput) -> Option<ArrangementInput> {
    // Move the entire row together: one split may otherwise be trapped
    // between its neighbor and a reserved treatment rail.
    let mut even = seed.clone();
    let mut modified = false;
    for piece in &raw[0].pieces {
        if piece.controls.len() != 2 || piece.source.is_some() || piece.corner_profile {
            continue;
        }
        let [a, b] = [0, 1].map(|i| affine(&piece.controls[i]));
        let interior = seed.contours[0]
            .pieces
            .iter()
            .enumerate()
            .filter_map(|(i, p)| {
                if p.source.is_some() || p.corner_profile {
                    return None;
                }
                let x = affine(&p.controls[0]);
                (piece.entity == p.entity && x != a && x != b && on_segment(&a, &b, &x))
                    .then_some((i, x))
            })
            .collect::<Vec<_>>();
        // Simultaneous displacements must not move any endpoint twice.
        for (j, (i, old)) in interior.iter().enumerate() {
            let t = Q::new((j + 1).into(), (interior.len() + 1).into());
            let new = planar::lerp(&a, &b, &t);
            if new != *old && !interior.iter().any(|(_, p)| p == &new) {
                move_site(&mut even, 0, *i, old, &new);
                modified = true;
            }
        }
    }
    (modified && ordered(&even)).then_some(even)
}
