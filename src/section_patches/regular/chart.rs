//! Real corners only. The face half-edge index stays attached through
//! subdivision; local fan spokes receive fresh consecutive opposite twins.
use super::*;
use crate::exact::{bezier, speed, sweep::Result};
use coons::{Forced, Part};

// Dyadic clocks keep restrictions of opposite sides small. Check *both*
// one-sided speeds at each joint after selecting these durations.
fn clock(parts: &[Part]) -> Result<Vec<Q>> {
    let cap = Q::from_integer(crate::tolerance::SECTION_SPEED_RATIO.into()).pow(2);
    let mut ranges = vec![];
    for (p, _, _) in parts {
        let (scale, r) = speed::clock(p, &cap)?.ok_or("section side speed indeterminate")?;
        if !scale.is_one() {
            return Err("section side requires clock change");
        }
        ranges.push(r);
    }
    let (durations, _) = speed::durations(&ranges, &cap)?;
    let mut t = Q::zero();
    let mut knots = vec![t.clone()];
    for pair in durations.windows(2) {
        t += &pair[0];
        let slack = pair.iter().min().unwrap() / Q::from_integer(4.into());
        let k = coons::dyadic_between(float(&(&t - &slack)), float(&(&t + &slack)))
            .unwrap_or_else(|| t.clone());
        knots.push(k);
    }
    knots.push(Q::one());
    let mut min = None;
    let mut max = Q::zero();
    for (pair, r) in knots.windows(2).zip(&ranges) {
        if pair[1] <= pair[0] {
            return Err("nonincreasing section clock");
        }
        let d = (&pair[1] - &pair[0]).pow(2);
        let lo = &r[0] / &d;
        min = Some(min.map_or(lo.clone(), |x: Q| x.min(lo)));
        max = max.max(&r[1] / &d);
    }
    if max > min.ok_or("empty section side")? * cap {
        let mut t = Q::zero();
        knots.truncate(1);
        for d in durations {
            t += d;
            knots.push(t.clone());
        }
    }
    Ok(knots)
}
fn chart(parts: &[Part], c: [usize; 4]) -> Result<(Q, CoonsPatch)> {
    let mut breaks = std::array::from_fn(|_| vec![]);
    for k in 0..4 {
        let mut side = vec![];
        let mut i = c[k];
        while i != c[(k + 1) % 4] {
            side.push(parts[i].clone());
            i = (i + 1) % parts.len();
        }
        if k >= 2 {
            side.reverse();
            for p in &mut side {
                p.0.reverse()
            }
        }
        breaks[k] = clock(&side)?;
    }
    let union = |a: usize, b: usize| {
        let mut ks = breaks[a].clone();
        ks.extend_from_slice(&breaks[b]);
        ks.sort();
        ks.dedup();
        ks
    };
    let params = Forced {
        u: union(0, 2),
        v: union(1, 3),
        breaks,
    };
    let patch = coons::nets_forced(parts, c, &unit(), &params)?;
    let mut bound = Q::zero();
    for (d, net) in &patch.nets {
        bound = bound.max(section_bound::certify(*d, net)?)
    }
    Ok((bound, patch))
}

// Split in the side clock, not halfway along the list of pieces.
fn halves(parts: &[Part]) -> Result<(Vec<Part>, Vec<Part>, P)> {
    let knots = clock(parts)?;
    let half = Q::new(1.into(), 2.into());
    let (mut left, mut right) = (vec![], vec![]);
    for (p, w) in parts.iter().zip(knots.windows(2)) {
        if w[1] <= half {
            left.push(p.clone())
        } else if w[0] >= half {
            right.push(p.clone())
        } else {
            let t = (&half - &w[0]) / (&w[1] - &w[0]);
            let (a, b) = bezier::split(&p.0, &t);
            let [s, e] = &p.2;
            let m = s + &t * (e - s);
            left.push((a, p.1, [s.clone(), m.clone()]));
            right.push((b, p.1, [m, e.clone()]));
        }
    }
    let mid = affine(&right.first().ok_or("empty half side")?.0[0]);
    Ok((left, right, mid))
}

type Choice = (Q, Vec<CoonsPatch>);
fn fan(parts: &[Part], corners: &[usize], edge: usize) -> Result<Choice> {
    let n = corners.len();
    let mut sides = vec![];
    for (k, &a) in corners.iter().enumerate() {
        let b = corners[(k + 1) % n];
        let mut chain = vec![];
        let mut i = a;
        while i != b {
            chain.push(parts[i].clone());
            i = (i + 1) % parts.len()
        }
        sides.push(halves(&chain)?);
    }
    let centre: [Q; 2] = std::array::from_fn(|d| {
        corners
            .iter()
            .map(|&i| affine(&parts[i].0[0])[d].clone())
            .sum::<Q>()
            / Q::from_integer(n.into())
    });
    let mut maps = vec![];
    let mut bound = Q::zero();
    for i in 0..n {
        let j = (i + n - 1) % n;
        let mut p = sides[i].0.clone();
        let k = p.len();
        p.push((segment(&sides[i].2, &centre), 2 * (edge + i), unit()));
        p.push((segment(&centre, &sides[j].2), 2 * (edge + j) + 1, unit()));
        p.extend(sides[j].1.clone());
        let (score, map) = chart(&p, [0, k, k + 1, k + 2])?;
        maps.push(map);
        bound = bound.max(score);
    }
    Ok((bound, maps))
}

// A smooth rim has no place for a tensor corner between consecutive
// exterior arcs. Terminate each side at an *internal* spoke instead.
// Keep the source arcs (including their clocks and IDs) intact. Chords
// between contracted endpoints bound the core in the opposite direction.
fn smooth(parts: &[Part], edge: usize) -> Result<Choice> {
    let n = parts.len();
    if !(3..=16).contains(&n) {
        return Err("smooth section span budget");
    }
    let rim: Vec<_> = parts.iter().map(|p| affine(&p.0[0])).collect();
    let centre: P =
        std::array::from_fn(|d| rim.iter().map(|p| &p[d]).sum::<Q>() / Q::from_integer(n.into()));
    let half = Q::new(1.into(), 2.into());
    let inner: Vec<_> = rim
        .iter()
        .map(|p| planar::lerp(&centre, p, &half))
        .collect();
    let mut core = vec![];
    let mut bound = Q::zero();
    let mut maps = vec![];
    for i in 0..n {
        let j = (i + 1) % n;
        let chord = 2 * (edge + n + i);
        let ring = [
            parts[i].clone(),
            (segment(&rim[j], &inner[j]), 2 * (edge + j) + 1, unit()),
            (segment(&inner[j], &inner[i]), chord + 1, unit()),
            (segment(&inner[i], &rim[i]), 2 * (edge + i), unit()),
        ];
        let (q, m) = chart(&ring, [0, 1, 2, 3])?;
        maps.push(m);
        bound = bound.max(q);
        core.push((segment(&inner[i], &inner[j]), chord, unit()));
    }
    let (q, fill) = if n == 4 {
        let (q, m) = chart(&core, [0, 1, 2, 3])?;
        (q, vec![m])
    } else {
        fan(&core, &(0..n).collect::<Vec<_>>(), edge + 2 * n)?
    };
    maps.extend(fill);
    Ok((bound.max(q), maps))
}

pub(super) fn plan(face: &faces::Face, edge: usize) -> Result<Choice> {
    let parts: Vec<Part> = face
        .sides
        .iter()
        .zip(&face.cycle)
        .map(|((p, _), h)| (p.clone(), *h, unit()))
        .collect();
    let corners: Vec<_> = (0..parts.len())
        .filter(|&i| !coons::smooth_at(&parts, i))
        .collect();
    let n = corners.len();
    if n == 0 {
        return smooth(&parts, edge);
    }
    if n < 3 {
        return Err("fewer than three true corners");
    }
    if n > 16 {
        return Err("section corner search budget");
    }
    let mut best: Option<Choice> = None;
    let mut reason = "no regular chart";
    let mut consider = |candidate: Result<Choice>| match candidate {
        Ok((q, maps)) => {
            if best
                .as_ref()
                .is_none_or(|(s, v)| (&q, maps.len()) < (s, v.len()))
            {
                best = Some((q, maps))
            }
        }
        Err(e) => reason = e,
    };
    for a in 0..n {
        for b in a + 1..n {
            for c in b + 1..n {
                for d in c + 1..n {
                    let indices = [a, b, c, d].map(|i| corners[i]);
                    consider(chart(&parts, indices).map(|(q, p)| (q, vec![p])));
                }
            }
        }
    }
    if n != 4
        || best
            .as_ref()
            .is_none_or(|(q, _)| q > &section_bound::limit())
    {
        match fan(&parts, &corners, edge) {
            Ok((q, maps)) => {
                if best
                    .as_ref()
                    .is_none_or(|(s, v)| (&q, maps.len()) < (s, v.len()))
                {
                    best = Some((q, maps))
                }
            }
            Err(e) => reason = e,
        }
    }
    best.ok_or(reason)
}
