//! Real corners only. The face half-edge index stays attached through
//! subdivision; local fan spokes receive fresh consecutive opposite twins.
use super::*;
use crate::exact::{bezier, speed, sweep::Result};
use coons::{Forced, Part};
use num_traits::Signed;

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
#[derive(Clone, Copy, PartialEq, Eq)]
enum Gauge {
    Original,
    Aligned,
    Local,
}

// A strict tensor corner needs two positively oriented incident
// rays, independently of the positive clocks and homogeneous gauge.
// Apply only when enumerating regular charts. A smooth joint may
// remain inside a side and a restored contact has its own proof.
fn strict_turn(parts: &[Part], i: usize) -> bool {
    let before = &parts[(i + parts.len() - 1) % parts.len()].0;
    let after = &parts[i].0;
    let p = affine(&after[0]);
    let u = planar::sub(&p, &affine(&before[before.len() - 2]));
    let v = planar::sub(&affine(&after[1]), &p);
    planar::cross2(&u, &v).is_positive()
}

// One ordered cycle, with exactly the same controls. Never carry
// a clock across a face, an orientation change or a new candidate.
type Clocks = BTreeMap<(usize, usize, bool), Result<Vec<Q>>>;
fn side_clock(parts: &[Part], start: usize, end: usize, backwards: bool) -> Result<Vec<Q>> {
    let mut side = vec![];
    let mut i = start;
    while i != end {
        side.push(parts[i].clone());
        i = (i + 1) % parts.len();
    }
    if backwards {
        side.reverse();
        for p in &mut side {
            p.0.reverse()
        }
    }
    clock(&side)
}

fn chart<C: Coefficient + Copy>(
    parts: &[Part],
    c: [usize; 4],
    gauge: Gauge,
) -> Result<(Q, CoonsPatch)> {
    timed_chart::<C>(parts, c, gauge, &mut Clocks::new())
}

fn timed_chart<C: Coefficient + Copy>(
    parts: &[Part],
    c: [usize; 4],
    gauge: Gauge,
    clocks: &mut Clocks,
) -> Result<(Q, CoonsPatch)> {
    let mut breaks = std::array::from_fn(|_| vec![]);
    for k in 0..4 {
        let (i, j, backwards) = (c[k], c[(k + 1) % 4], k >= 2);
        breaks[k] = clocks
            .entry((i, j, backwards))
            .or_insert_with(|| side_clock(parts, i, j, backwards))
            .clone()?;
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
    let build = |p: &[Part]| {
        let patch = coons::nets_forced(p, c, &unit(), &params)?;
        let mut bound = Q::zero();
        for (d, net) in &patch.nets {
            bound = bound.max(section_bound::certify_at_width::<C>(*d, net)?)
        }
        Ok((bound, patch))
    };
    match build(parts) {
        Err(first @ section_bound::STORAGE_WIDE) if gauge == Gauge::Local => {
            let retry = local_weights(parts).and_then(|p| build(&p));
            retry.map_err(|_| first)
        }
        other => other,
    }
}

#[cfg(test)]
mod local_tests;

fn local_weights(parts: &[Part]) -> Result<Vec<Part>> {
    let weights = crate::exact::vector::planar_joint_weights(
        &parts.iter().map(|p| p.0.as_slice()).collect::<Vec<_>>(),
    )?;
    let n = parts.len();
    parts
        .iter()
        .enumerate()
        .map(|(i, (p, edge, interval))| {
            let a = &weights[i] / &p[0][2];
            let b = &weights[(i + 1) % n] / &p[p.len() - 1][2];
            let rows = if a == b {
                p.iter().map(|h| h.clone().map(|x| x * &a)).collect()
            } else {
                bezier::multiply_linear(p, &a, &b)?
            };
            Ok((rows, *edge, interval.clone()))
        })
        .collect()
}

// An affine line between two rational points has an exact midpoint
// whose denominator can be a product. Use positive integer multiples
// of their homogeneous denominators as barycentric weights. The join
// is still on the same line. Its denominator divides the weight sum.
fn balanced(p: &P, q: &P) -> Q {
    use num_integer::Integer;
    let denom = |v: &P| v[0].denom().lcm(v[1].denom());
    let d = denom(p).max(denom(q));
    let w = |x: &P| {
        let v = denom(x);
        (&d * 4usize).div_ceil(&v) * v
    };
    let (a, b) = (w(p), w(q));
    Q::new(b.clone(), a + b)
}

// Interior fan positions are free. Select simple fractions near the
// arithmetic mean, then run all chart and shell checks unchanged.
fn hub(parts: &[Part], corners: &[usize], mean: P) -> Result<P> {
    use crate::exact::polynomial::simplest_between;
    let mut hub = mean;
    for d in 0..2 {
        let p: Vec<_> = corners
            .iter()
            .map(|&i| affine(&parts[i].0[0])[d].clone())
            .collect();
        let delta = (p.iter().max().unwrap() - p.iter().min().unwrap())
            / Q::from_integer((corners.len() * corners.len()).into());
        let x = &hub[d];
        let s = simplest_between((x.abs() - &delta).max(Q::zero()), x.abs() + delta)?;
        hub[d] = if x < &Q::zero() { -s } else { s };
    }
    Ok(hub)
}

// Split in the side clock, not halfway along the list of pieces.
fn halves(parts: &[Part]) -> Result<(Vec<Part>, Vec<Part>, P)> {
    slice(parts, false)
}

fn slice(parts: &[Part], compact: bool) -> Result<(Vec<Part>, Vec<Part>, P)> {
    let knots = clock(parts)?;
    let half = if compact
        && parts.len() == 1
        && parts[0].0.len() == 2
        && parts[0].0[0][2] == parts[0].0[1][2]
    {
        balanced(&affine(&parts[0].0[0]), &affine(&parts[0].0[1]))
    } else {
        Q::new(1.into(), 2.into())
    };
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
fn fan<C: Coefficient + Copy>(
    parts: &[Part],
    corners: &[usize],
    edge: usize,
    gauge: Gauge,
) -> Result<Choice> {
    fan_at::<C>(parts, corners, edge, gauge, false)
}

fn fan_at<C: Coefficient + Copy>(
    parts: &[Part],
    corners: &[usize],
    edge: usize,
    gauge: Gauge,
    compact: bool,
) -> Result<Choice> {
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
        sides.push(slice(&chain, compact)?);
    }
    let centre: [Q; 2] = std::array::from_fn(|d| {
        corners
            .iter()
            .map(|&i| affine(&parts[i].0[0])[d].clone())
            .sum::<Q>()
            / Q::from_integer(n.into())
    });
    let centre = if compact {
        hub(parts, corners, centre)?
    } else {
        centre
    };
    let mut maps = vec![];
    let mut bound = Q::zero();
    for i in 0..n {
        let j = (i + n - 1) % n;
        let mut p = sides[i].0.clone();
        let k = p.len();
        let spoke = |m: usize| -> Result<Vec<H>> {
            let w = if gauge == Gauge::Aligned {
                sides[m].1[0].0[0][2].clone()
            } else {
                Q::one()
            };
            weights::straight(&sides[m].2, &centre, &w, &Q::one())
        };
        let mut back = spoke(j)?;
        back.reverse();
        p.push((spoke(i)?, 2 * (edge + i), unit()));
        p.push((back, 2 * (edge + j) + 1, unit()));
        p.extend(sides[j].1.clone());
        let (score, map) = chart::<C>(&p, [0, k, k + 1, k + 2], gauge)?;
        maps.push(map);
        bound = bound.max(score);
    }
    Ok((bound, maps))
}

// Two real corners and two prescribed opposite seam vertices. Preserve
// the four clocks verbatim so neighbors can use half-interval restrictions.
pub(in crate::section_patches) fn split_diagonal(edges: [Vec<H>; 4]) -> Result<Vec<CoonsPatch>> {
    let mut maps = Vec::new();
    for start in [0, 2] {
        let a = &edges[start];
        let b = &edges[start + 1];
        let chord = vec![
            b.last().ok_or("missing side")?.clone(),
            a.first().ok_or("missing side")?.clone(),
        ];
        let parts = [
            (a.clone(), start, unit()),
            (b.clone(), start + 1, unit()),
            (chord, 4 + start / 2, unit()),
        ];
        let (_, children) = fan::<i128>(&parts, &[0, 1, 2], 3 + 3 * (start / 2), Gauge::Original)?;
        maps.extend(children);
    }
    Ok(maps)
}

// The two half-side points and either original corner form a
// three-corner sector. Both fans use the same oriented chord clock.
fn two_corners<C: Coefficient + Copy>(
    parts: &[Part],
    corners: &[usize],
    edge: usize,
    gauge: Gauge,
) -> Result<Choice> {
    let [a, b] = corners else {
        return Err("expected two corners");
    };
    let other: Vec<_> = parts[*b..].iter().chain(&parts[..*a]).cloned().collect();
    let sides = [halves(&parts[*a..*b])?, halves(&other)?];
    let mut bound = Q::zero();
    let mut maps = vec![];
    for i in 0..2 {
        let j = 1 - i;
        let mut chain = sides[i].1.clone();
        let k = chain.len();
        chain.extend(sides[j].0.clone());
        let l = chain.len();
        let weight = |s: usize| {
            if gauge == Gauge::Aligned {
                sides[s].1[0].0[0][2].clone()
            } else {
                Q::one()
            }
        };
        let chord = weights::straight(&sides[j].2, &sides[i].2, &weight(j), &weight(i))?;
        chain.push((chord, 2 * edge + i, unit()));
        let (q, charts) = fan::<C>(&chain, &[0, k, l], edge + 1 + 3 * i, gauge)?;
        bound = bound.max(q);
        maps.extend(charts);
    }
    Ok((bound, maps))
}

// A smooth rim has no place for a tensor corner between consecutive
// exterior arcs. Terminate each side at an *internal* spoke instead.
// Keep the source arcs (including their clocks and IDs) intact. Chords
// between contracted endpoints bound the core in the opposite direction.
fn smooth<C: Coefficient + Copy>(parts: &[Part], edge: usize, gauge: Gauge) -> Result<Choice> {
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
        let spoke = |m: usize| -> Result<Vec<H>> {
            let w = if gauge == Gauge::Aligned {
                parts[m].0[0][2].clone()
            } else {
                Q::one()
            };
            weights::straight(&rim[m], &inner[m], &w, &Q::one())
        };
        let mut back = spoke(i)?;
        back.reverse();
        let ring = [
            parts[i].clone(),
            (spoke(j)?, 2 * (edge + j) + 1, unit()),
            (segment(&inner[j], &inner[i]), chord + 1, unit()),
            (back, 2 * (edge + i), unit()),
        ];
        let (q, m) = chart::<C>(&ring, [0, 1, 2, 3], gauge)?;
        maps.push(m);
        bound = bound.max(q);
        core.push((segment(&inner[i], &inner[j]), chord, unit()));
    }
    let (q, fill) = if n == 4 {
        let (q, m) = chart::<C>(&core, [0, 1, 2, 3], gauge)?;
        (q, vec![m])
    } else {
        fan::<C>(&core, &(0..n).collect::<Vec<_>>(), edge + 2 * n, gauge)?
    };
    maps.extend(fill);
    Ok((bound.max(q), maps))
}

/// A factorization is expressed on the ordered cycle of the actual face,
/// not as a position in the chart search. Its side clocks follow this policy.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(super) enum Factorization {
    Quad([usize; 4]),
    Fan,
    Smooth,
}

type PlannedChart = (Q, Vec<CoonsPatch>, Factorization);

pub(super) fn plan(face: &faces::Face, edge: usize) -> Result<PlannedChart> {
    choose(face, edge, None)
}

pub(super) fn choose(
    face: &faces::Face,
    edge: usize,
    locked: Option<Factorization>,
) -> Result<PlannedChart> {
    with_weights::<i64>(face, edge, locked, false, super::Layout::Regular)
}
// Only choose a chart layout here. Keep both controls and the original
// join. Never identify entities or alter a boundary by this angle test.
fn shallow(a: &[H], b: &[H]) -> bool {
    use crate::{
        exact::planar::{cross2, dot, sub},
        tolerance::COLUMN_RELATIVE,
    };
    let o = affine(&b[0]);
    let u = sub(&o, &affine(&a[a.len() - 2]));
    let v = sub(&affine(&b[1]), &o);
    let uv = dot(&u, &v);
    if uv <= Q::zero() {
        return false;
    }
    let eps = Q::new(
        COLUMN_RELATIVE.numerator.into(),
        COLUMN_RELATIVE.denominator.into(),
    );
    cross2(&u, &v).pow(2) <= eps.pow(2) * dot(&u, &u) * dot(&v, &v)
}

fn continuation(face: &faces::Face, i: usize) -> bool {
    use faces::Origin::Contour;
    let n = face.sides.len();
    let (
        a,
        Contour {
            contour: x,
            entity: p,
            source: s,
        },
    ) = &face.sides[(i + n - 1) % n]
    else {
        return false;
    };
    let (
        b,
        Contour {
            contour: y,
            entity: q,
            source: t,
        },
    ) = &face.sides[i]
    else {
        return false;
    };
    x == y
        && ((a.len() == 2 && b.len() == 2 && super::super::common_line((p, s), (q, t)))
            || ((a.len() == 3 || b.len() == 3) && shallow(a, b)))
}

pub(super) fn with_weights<C: Coefficient + Copy>(
    face: &faces::Face,
    edge: usize,
    locked: Option<Factorization>,
    align: bool,
    layout: super::Layout,
) -> Result<PlannedChart> {
    let column = layout != super::Layout::Regular;
    let alternate = matches!(layout, super::Layout::Alternate | super::Layout::LocalGauge);
    let gauge = if align {
        Gauge::Aligned
    } else if matches!(layout, super::Layout::LocalGauge | super::Layout::Stations) {
        Gauge::Local
    } else {
        Gauge::Original
    };
    use Factorization::*;
    let parts: Vec<Part> = face
        .sides
        .iter()
        .zip(&face.cycle)
        .map(|((p, _), h)| (p.clone(), *h, unit()))
        .collect();
    let corners: Vec<_> = (0..parts.len())
        .filter(|&i| !coons::smooth_at(&parts, i) && !(column && continuation(face, i)))
        .collect();
    let n = corners.len();
    if n == 0 && locked.is_none_or(|f| f == Smooth) {
        return smooth::<C>(&parts, edge, gauge).map(|(q, m)| (q, m, Smooth));
    }
    if column && n == 2 && locked.is_none() {
        return two_corners::<C>(&parts, &corners, edge, gauge).map(|(q, m)| (q, m, Fan));
    }
    if n < 3 {
        return Err("fewer than three true corners");
    }
    if n > super::MAX_CORNERS {
        return Err("section corner search budget");
    }
    let mut clocks = Clocks::new();
    let mut quad =
        |indices| timed_chart::<C>(&parts, indices, gauge, &mut clocks).map(|(q, m)| (q, vec![m]));
    if layout == super::Layout::Stations && locked.is_none() {
        // Prefer true corners incident to the outer support. Inner
        // direction changes then remain internal knots on one side.
        let outer = |i: usize| matches!(face.sides[i].1, Origin::Contour { contour: 0, .. });
        let c = corners
            .iter()
            .copied()
            .filter(|&i| outer(i) || outer((i + parts.len() - 1) % parts.len()))
            .collect::<Vec<_>>();
        let target = if c.len() == 4 { &c } else { &corners };
        let indices: [usize; 4] = target
            .as_slice()
            .try_into()
            .map_err(|_| "no four station corners")?;
        let (q, m) = quad(indices)?;
        return Ok((q, m, Quad(indices)));
    }
    if let Some(f) = locked {
        let (q, maps) = match f {
            Quad(c)
                if c.windows(2).all(|p| p[0] < p[1]) && c.iter().all(|i| corners.contains(i)) =>
            {
                quad(c)?
            }
            Fan => fan::<C>(&parts, &corners, edge, gauge).or_else(|why| {
                if alternate {
                    fan_at::<C>(&parts, &corners, edge, gauge, true)
                } else {
                    Err(why)
                }
            })?,
            _ => return Err("invalid retained chart corners"),
        };
        return Ok((q, maps, f));
    }
    let mut best: Option<PlannedChart> = None;
    let mut reason = "no regular chart";
    let mut consider =
        |candidate: Result<Choice>, how, best: &mut Option<PlannedChart>| match candidate {
            Ok((q, maps)) => {
                if best
                    .as_ref()
                    .is_none_or(|(s, v, _)| (&q, maps.len()) < (s, v.len()))
                {
                    *best = Some((q, maps, how))
                }
            }
            Err(e) => reason = e,
        };
    let turns: Vec<_> = corners
        .iter()
        .map(|&i| n == 4 || strict_turn(&parts, i))
        .collect();
    for a in 0..n {
        for b in a + 1..n {
            for c in b + 1..n {
                for d in c + 1..n {
                    if [a, b, c, d].iter().any(|&i| !turns[i]) {
                        continue;
                    }
                    let indices = [a, b, c, d].map(|i| corners[i]);
                    consider(quad(indices), Quad(indices), &mut best);
                }
            }
        }
    }
    if n != 4
        || best
            .as_ref()
            .is_none_or(|(q, _, _)| q > &section_bound::limit())
    {
        consider(fan::<C>(&parts, &corners, edge, gauge), Fan, &mut best);
    }
    // A fan with different interior coordinates must go through the
    // ordinary net proof. Keep all previously representable charts.
    if alternate && best.is_none() {
        if let Ok((q, maps)) = fan_at::<C>(&parts, &corners, edge, gauge, true) {
            return Ok((q, maps, Fan));
        }
    }
    best.ok_or(reason)
}

/// One polygonal search only. The chart proof depends on the complete
/// ordered and oriented side nets, not on the arrangement's half-edge ids.
/// Do not key by endpoints alone, or rotate the starting side: a cyclic tie
/// can change the tensor clocks. The body and its incidence are never cached.
#[derive(Default)]
pub(super) struct Cache {
    faces: BTreeMap<Vec<Vec<H>>, Result<PlannedChart>>,
    controls: usize,
}

impl Cache {
    pub(super) fn plan(&mut self, face: &faces::Face, edge: usize) -> Result<PlannedChart> {
        let key: Vec<_> = face.sides.iter().map(|(p, _)| p.clone()).collect();
        let n = key.len();
        if n != face.cycle.len() {
            return Err("inconsistent chart boundary");
        }
        let mut choice = if let Some(value) = self.faces.get(&key) {
            value.clone()?
        } else {
            // Names 0..n denote boundary slots. Synthetic twins start at
            // 2*n, so they cannot collide with any of those slots.
            let mut local = face.clone();
            local.cycle = (0..n).collect();
            let value = plan(&local, n);
            let size = key.iter().map(Vec::len).sum::<usize>()
                + value.as_ref().map_or(0, |(_, maps, _)| {
                    maps.iter()
                        .flat_map(|m| &m.nets)
                        .map(|(_, net)| net.len())
                        .sum()
                });
            // Saturation only stops insertion. It must not consume search
            // slots, change tie order, or reject an otherwise valid layout.
            if self.controls + size <= crate::exact::spline::MAX_CONTROLS {
                self.controls += size;
                self.faces.insert(key, value.clone());
            }
            value?
        };
        for piece in choice.1.iter_mut().flat_map(|m| &mut m.layout) {
            piece.origin = if piece.origin < n {
                face.cycle[piece.origin]
            } else {
                // Shift the synthetic twin base by whole edges, preserving
                // both orientation and all subdivision fractions.
                2 * edge
                    + piece
                        .origin
                        .checked_sub(2 * n)
                        .ok_or("invalid local twin")?
            };
        }
        Ok(choice)
    }
}

#[cfg(test)]
mod reuse_tests {
    use super::*;

    fn polygon(x: i64, cycle: [usize; 3]) -> faces::Face {
        let points: [P; 3] =
            [[0, 0], [x, 0], [0, 6]].map(|xy| xy.map(|v| Q::from_integer(v.into())));
        faces::Face {
            cycle: cycle.to_vec(),
            sides: (0..3)
                .map(|i| (segment(&points[i], &points[(i + 1) % 3]), Origin::Cut))
                .collect(),
            probe: [0.; 2],
        }
    }

    #[test]
    fn only_a_strict_regular_turn_can_be_a_tensor_corner() {
        let mut face = polygon(5, [0, 2, 4]);
        let mut parts: Vec<Part> = face
            .sides
            .drain(..)
            .enumerate()
            .map(|(i, (p, _))| (p, i, unit()))
            .collect();
        assert!(strict_turn(&parts, 0));
        let pole = |x: i64, y: i64| [x, y, 2].map(|v| Q::from_integer(v.into()));
        // At the common endpoint the tangent of the outgoing arc
        // controls the sign. Its chord stays identical in every test.
        parts[0].0.insert(1, pole(0, 3));
        assert!(!strict_turn(&parts, 0));
        parts[0].0[1] = pole(0, -3);
        assert!(!strict_turn(&parts, 0));
        parts[0].0[1] = pole(-1, 3);
        assert!(!strict_turn(&parts, 0));
        parts[0].0[1] = pole(1, 3);
        assert!(strict_turn(&parts, 0));
    }

    #[test]
    fn ordered_nets_distinguish_coincident_endpoints() {
        let mut cache = Cache::default();
        let mut face = polygon(8, [0, 2, 4]);
        cache.plan(&face, 3).unwrap();
        face.cycle.rotate_left(1);
        face.sides.rotate_left(1);
        cache.plan(&face, 3).unwrap();
        assert_eq!(cache.faces.len(), 2);
        // Same endpoints, but one side is now a quadratic Bezier arc.
        let control = [4, 4, 1].map(|v| Q::from_integer(v.into()));
        face.sides[0].0.insert(1, control);
        for _ in 0..2 {
            assert_eq!(
                format!("{:?}", cache.plan(&face, 3)),
                format!("{:?}", plan(&face, 3))
            );
            assert_eq!(cache.faces.len(), 3);
        }
        face.cycle.pop();
        assert_eq!(
            cache.plan(&face, 3).unwrap_err(),
            "inconsistent chart boundary"
        );
    }

    #[test]
    fn reuse_rebinds_every_half_edge_and_fan_twin() {
        let mut cache = Cache::default();
        for (face, base, size) in [
            (polygon(8, [0, 2, 4]), 3, 1),
            (polygon(8, [7, 9, 3]), 17, 1),
            (polygon(9, [7, 9, 3]), 17, 2),
        ] {
            let actual = cache.plan(&face, base).unwrap();
            assert_eq!(actual.1.len(), 3);
            assert_eq!(
                format!("{actual:?}"),
                format!("{:?}", plan(&face, base).unwrap())
            );
            assert_eq!(cache.faces.len(), size);
        }
        cache.controls = crate::exact::spline::MAX_CONTROLS;
        let next = polygon(12, [15, 3, 18]);
        assert_eq!(
            format!("{:?}", cache.plan(&next, 20)),
            format!("{:?}", plan(&next, 20))
        );
        assert_eq!(cache.faces.len(), 2);
    }
}
