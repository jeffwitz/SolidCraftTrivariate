//! Conforming few-patch layout (option A, owner decisions of 2026-12-05).
//!
//! Cuts stop only on contours (`cuts::conforming_cuts`). A face may have any
//! number N of junctions: it is one tensor patch whose four corners are its
//! best geometric corners; the other junctions are C0 knots of the patch
//! sides, so the patch passes through every material point of its contour.
//!
//! Conformity comes from one global parametrization: every piece of the
//! arrangement gets a positive integer length, shared by the two faces it
//! separates, such that opposite sides of every patch have equal totals.
//! Patch parameters are then integer positions over that total; an interface
//! maps positions to positions by a shift (or a reflection), so the knots of
//! both sides coincide and the closure of the knot sets stays within the
//! integers of each side: it is finite by construction.

use super::coons::{self, Forced, Part};
use super::faces::Face;
use super::geometry::*;
use crate::exact::bezier::Q;
use num_traits::Zero;
use std::collections::{BTreeMap, BTreeSet};

type Result<T> = std::result::Result<T, &'static str>;

/// Length budget of the quantization (balancing steps).
const MAX_STEPS: usize = 10_000;
/// Integer units per shortest part: finer units follow the geometric
/// lengths more closely.
const RESOLUTION: f64 = 1.0;

/// A part of a face, keyed by its arrangement edge and the subinterval of
/// that edge it covers (in the edge direction).
type Key = (usize, [Q; 2]);

pub(crate) struct FaceLayout {
    pub parts: Vec<Part>,
    pub corners: [usize; 4],
    /// Part indices of each side, in the side's Coons parameter direction.
    pub sides: [Vec<usize>; 4],
    /// Physical start point of every part in its side's Coons direction.
    pub starts: Vec<P>,
    pub keys: Vec<Key>,
}

/// Corners, sides and part keys of one face. Faces with fewer than four
/// pieces get their longest boundary (non-interface) piece halved.
pub(crate) fn layout(face: &Face, interface: &dyn Fn(usize) -> bool) -> Result<FaceLayout> {
    let mut parts: Vec<Part> = face
        .sides
        .iter()
        .enumerate()
        .map(|(i, (c, _))| (c.clone(), i, [Q::zero(), Q::from_integer(1.into())]))
        .collect();
    while parts.len() < 4 {
        let k = (0..parts.len())
            .filter(|&k| !interface(parts[k].1))
            .max_by(|&a, &b| {
                coons::length(&parts[a].0)
                    .partial_cmp(&coons::length(&parts[b].0))
                    .unwrap()
            })
            .ok_or("section_patches_face_without_free_piece")?;
        let (piece, origin, [a, b]) = parts[k].clone();
        let (l, r) = split_at(&piece, &Q::new(1.into(), 2.into()));
        let mid = (&a + &b) / Q::from_integer(2.into());
        parts.splice(
            k..=k,
            [(l, origin, [a, mid.clone()]), (r, origin, [mid, b])],
        );
    }
    let c = coons::certified_corners(&parts).ok_or("section_patches_corners")?;
    let n = parts.len();
    let mut starts = vec![[Q::zero(), Q::zero()]; n];
    let mut sides: Vec<Vec<usize>> = Vec::new();
    for k in 0..4 {
        let mut idx = Vec::new();
        let mut i = c[k];
        while i != c[(k + 1) % 4] {
            idx.push(i);
            i = (i + 1) % n;
        }
        let forward = k < 2;
        if !forward {
            idx.reverse();
        }
        for &i in &idx {
            let p = &parts[i].0;
            starts[i] = affine(if forward { &p[0] } else { p.last().unwrap() });
        }
        sides.push(idx);
    }
    let keys = parts
        .iter()
        .map(|(_, origin, [a, b])| {
            let h = face.cycle[*origin];
            let along = h % 2 == 0;
            let one = Q::from_integer(1.into());
            let interval = if along {
                [a.clone(), b.clone()]
            } else {
                [&one - b, &one - a]
            };
            (h / 2, interval)
        })
        .collect();
    Ok(FaceLayout {
        parts,
        corners: c,
        sides: sides.try_into().map_err(|_| "section_patches_sides")?,
        starts,
        keys,
    })
}

/// Positive integer lengths of all parts with equal opposite-side totals in
/// every patch: start from the geometric lengths in units of the shortest
/// part, then lengthen the shorter side of an unbalanced pair (its longest
/// part) until every pair balances.
fn quantize(layouts: &[FaceLayout]) -> Result<BTreeMap<Key, u64>> {
    let mut geometric: BTreeMap<Key, f64> = BTreeMap::new();
    for l in layouts {
        for (part, key) in l.parts.iter().zip(&l.keys) {
            geometric
                .entry(key.clone())
                .or_insert_with(|| coons::length(&part.0));
        }
    }
    let unit = geometric.values().cloned().fold(f64::INFINITY, f64::min) / RESOLUTION;
    let mut length: BTreeMap<Key, u64> = geometric
        .iter()
        .map(|(k, g)| (k.clone(), (g / unit).round().max(1.0) as u64))
        .collect();
    for _ in 0..MAX_STEPS {
        let mut balanced = true;
        for l in layouts {
            for (a, b) in [(0, 2), (1, 3)] {
                let total = |s: usize| l.sides[s].iter().map(|&i| length[&l.keys[i]]).sum::<u64>();
                let (ta, tb) = (total(a), total(b));
                if ta == tb {
                    continue;
                }
                balanced = false;
                let (short, gap) = if ta < tb { (a, tb - ta) } else { (b, ta - tb) };
                let &i = l.sides[short]
                    .iter()
                    .max_by(|&&x, &&y| {
                        geometric[&l.keys[x]]
                            .partial_cmp(&geometric[&l.keys[y]])
                            .unwrap()
                    })
                    .ok_or("section_patches_empty_side")?;
                *length.get_mut(&l.keys[i]).unwrap() += gap;
            }
        }
        if balanced {
            return Ok(length);
        }
    }
    Err("section_patches_quantization_diverges")
}

/// Imposed breaks and knots of every face: integer positions over the side
/// totals, closed under the interface correspondences.
pub(crate) fn conforming_knots(layouts: &[FaceLayout]) -> Result<Vec<Forced>> {
    let length = quantize(layouts)?;
    // Positions of every part on its side, and side totals.
    let mut place: Vec<Vec<(usize, u64, u64)>> = Vec::new(); // (side, start, length) per part
    let mut totals: Vec<[u64; 4]> = Vec::new();
    for l in layouts {
        let mut p = vec![(0, 0, 0); l.parts.len()];
        let mut t = [0; 4];
        for s in 0..4 {
            let mut at = 0;
            for &i in &l.sides[s] {
                let x = length[&l.keys[i]];
                p[i] = (s, at, x);
                at += x;
            }
            t[s] = at;
        }
        place.push(p);
        totals.push(t);
    }
    // Knot sets of every face along u (sides 0, 2) and v (sides 1, 3).
    let mut sets: Vec<[BTreeSet<u64>; 2]> = place
        .iter()
        .map(|p| {
            let mut s = [BTreeSet::new(), BTreeSet::new()];
            for &(side, start, x) in p {
                s[side % 2].insert(start);
                s[side % 2].insert(start + x);
            }
            s
        })
        .collect();
    // Interface correspondences: parts with equal keys in two faces.
    let mut by_key: BTreeMap<&Key, Vec<(usize, usize)>> = BTreeMap::new();
    for (f, l) in layouts.iter().enumerate() {
        for (i, key) in l.keys.iter().enumerate() {
            by_key.entry(key).or_default().push((f, i));
        }
    }
    let links: Vec<[(usize, usize); 2]> = by_key
        .values()
        .filter_map(|v| (v.len() == 2).then(|| [v[0], v[1]]))
        .collect();
    loop {
        let mut changed = false;
        for &[(f, i), (g, j)] in &links {
            let (sf, af, x) = place[f][i];
            let (sg, ag, _) = place[g][j];
            let same = layouts[f].starts[i] == layouts[g].starts[j];
            let map = |s: u64| {
                if same {
                    ag + (s - af)
                } else {
                    ag + x - (s - af)
                }
            };
            let back = |s: u64| {
                if same {
                    af + (s - ag)
                } else {
                    af + x - (s - ag)
                }
            };
            let from_f: Vec<u64> = sets[f][sf % 2].range(af..=af + x).copied().collect();
            for s in from_f {
                changed |= sets[g][sg % 2].insert(map(s));
            }
            let from_g: Vec<u64> = sets[g][sg % 2].range(ag..=ag + x).copied().collect();
            for s in from_g {
                changed |= sets[f][sf % 2].insert(back(s));
            }
        }
        if !changed {
            break;
        }
    }
    let ratio = |a: u64, b: u64| Q::new((a as i64).into(), (b as i64).into());
    let mut out = Vec::new();
    for (f, l) in layouts.iter().enumerate() {
        let breaks: [Vec<Q>; 4] = std::array::from_fn(|s| {
            let mut b = vec![Q::zero()];
            let mut at = 0;
            for &i in &l.sides[s] {
                at += place[f][i].2;
                b.push(ratio(at, totals[f][s]));
            }
            b
        });
        let u = sets[f][0].iter().map(|&s| ratio(s, totals[f][0])).collect();
        let v = sets[f][1].iter().map(|&s| ratio(s, totals[f][1])).collect();
        out.push(Forced { breaks, u, v });
    }
    Ok(out)
}

pub(crate) fn owners(faces: &[Face]) -> BTreeMap<usize, usize> {
    faces
        .iter()
        .enumerate()
        .flat_map(|(i, f)| f.cycle.iter().map(move |&h| (h, i)))
        .collect()
}
