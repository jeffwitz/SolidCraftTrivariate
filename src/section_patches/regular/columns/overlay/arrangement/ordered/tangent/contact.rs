use super::*;
use crate::exact::polynomial::{rational_sqrt, simplest_between};

// A closed loop can also be made of individually authored arcs.
// Only a whole circle entity has artificial quadrants that may move.
// prepare_loops retains the feature order and the order of its loops.
pub(super) fn generated(features: &[Feature]) -> impl Iterator<Item = bool> + '_ {
    features
        .iter()
        .flat_map(|f| (0..f.loops.len()).map(move |i| f.circles.contains(&i)))
}

/// Only allow a phase change on a complete untrimmed circle. Its
/// authored geometry, centre and radius stay fixed.
pub(super) fn disk(path: &Loop) -> Option<(P, Q)> {
    let circle = support(path.spans.first()?).ok()?;
    path.spans
        .iter()
        .all(|a| support(a).is_ok_and(|q| q == circle))
        .then_some(circle)
}

/// A rational change of phase, checked against the original whole circle.
pub(super) fn shift(path: &mut Loop, center: &P) -> Result<()> {
    turn(
        path,
        center,
        &Q::new(3.into(), 5.into()),
        &Q::new(4.into(), 5.into()),
    )
}

pub(super) fn turn(path: &mut Loop, center: &P, c: &Q, s: &Q) -> Result<()> {
    let (observed, r2) = disk(path).ok_or("incomplete circular profile")?;
    if &observed != center || c * c + s * s != Q::one() {
        return Err("invalid circular phase".into());
    }
    similarity(path, center, c, s, r2)
}

pub(super) fn similarity(path: &mut Loop, center: &P, c: &Q, s: &Q, r2: Q) -> Result<()> {
    for arc in &mut path.spans {
        for h in &mut arc.controls {
            let u = &h[0] - &center[0] * &h[2];
            let v = &h[1] - &center[1] * &h[2];
            h[0] = &center[0] * &h[2] + c * &u - s * &v;
            h[1] = &center[1] * &h[2] + s * &u + c * &v;
        }
    }
    if disk(path) != Some((center.clone(), r2)) {
        return Err("phase changed circular support".into());
    }
    Ok(())
}

// Isolate the radial projection in the original rational clock. Try
// points in its outward half-neighbourhood, then check the full chord
// against the circle. Search depth only limits proposals.
fn adjust(p: &P, other: &P, s: &Span, limit: &Q, c: &P, r2: &Q) -> Result<Option<P>> {
    let [a, b] = ends(s);
    let pos = planar::orient(c, &a, &b).signum();
    let cross = |a: &P, b: &P| planar::orient(c, a, b) * &pos;
    if cross(&a, p).is_negative() || cross(p, &b).is_negative() {
        return Ok(None);
    }
    let mut l = Q::zero();
    let mut h = Q::one();
    for _ in 0..44 {
        let m = (&l + &h) / Q::from_integer(2.into());
        if cross(&point(s, &m), p).is_positive() {
            l = m
        } else {
            h = m
        }
    }
    let dir = cross(p, other).signum();
    for n in 0..6 {
        let du = relative() / Q::from_integer((4 << n).into());
        let mut interval = [&l + &dir * &du / Q::from_integer(2.into()), &l + &dir * &du];
        interval.sort();
        if interval[0] < Q::zero() || interval[1] > Q::one() {
            continue;
        }
        let Ok(t) = simplest_between(interval[0].clone(), interval[1].clone()) else {
            continue;
        };
        let x = point(s, &t);
        if norm(&planar::sub(&x, p)) > *limit {
            continue;
        }
        let v = planar::sub(&x, c);
        if norm(&v) != *r2 {
            return Err("tip left the circular support".into());
        }
        let d = planar::dot(&v, &planar::sub(other, &x));
        if d.is_positive() {
            return Ok(Some(x));
        }
    }
    Ok(None)
}

struct Pivot {
    tip: P,
    center: P,
    local2: Q,
    forward: bool,
}

pub(super) fn neighbours(l: &Loop, j: usize) -> Option<[P; 3]> {
    let left = &l.spans[j];
    let right = &l.spans[(j + 1) % l.spans.len()];
    if left.controls.len() != 2 || right.controls.len() != 2 {
        return None;
    }
    let [a, p] = ends(left);
    Some([a, p, ends(right)[1].clone()])
}

fn detect(loops: &[Loop], targets: &guide::Targets) -> Result<BTreeMap<Corner, Pivot>> {
    let disks: Vec<_> = loops
        .iter()
        .filter_map(|m| disk(m).map(|d| (m, d)))
        .collect();
    let eps2 = relative().pow(2);
    let mut tips = BTreeMap::new();
    for (i, l) in loops.iter().enumerate() {
        for j in 0..l.spans.len() {
            let Some([prev, p, next]) = neighbours(l, j) else {
                continue;
            };
            let local = norm(&planar::sub(&next, &p)).min(norm(&planar::sub(&prev, &p)));
            for (m, (c, r2)) in &disks {
                let v = planar::sub(&p, c);
                let d2 = norm(&v);
                let local2 = local.clone().min(r2.clone());
                // Necessary radial proximity. Final distance is tested directly.
                let budget = &eps2 * &local2;
                if (&d2 - r2).pow(2) > Q::from_integer(9.into()) * &budget * r2 {
                    continue;
                }
                for (far, index) in [(&prev, j), (&next, (j + 1) % l.spans.len())] {
                    if let Some(t) = targets.get(&(i, j)) {
                        if t.line != l.spans[index].entity_id
                            || &t.center != c
                            || t.radius.pow(2) != *r2
                        {
                            continue;
                        }
                    }
                    let u = planar::sub(far, &p);
                    let along = planar::dot(&u, &v);
                    if along.pow(2) > norm(&u) * r2 * &eps2 {
                        continue;
                    }
                    if &d2 == r2 && along.is_zero() {
                        continue;
                    }
                    for arc in &m.spans {
                        if let Some(tip) = adjust(&p, far, arc, &budget, c, r2)? {
                            let pivot = Pivot {
                                tip,
                                center: c.clone(),
                                local2: local2.clone(),
                                forward: far == &next,
                            };
                            if tips.insert((i, j), pivot).is_some() {
                                return Err("ambiguous disk endpoint".into());
                            }
                        }
                    }
                }
            }
        }
    }
    Ok(tips)
}

// Preserve a second support through the centre when its opposite endpoint
// is also within its own local budget. Give concentric loops a common seam.
fn radial(
    features: &[Feature],
    loops: &mut [Loop],
    pivots: &BTreeMap<Corner, Pivot>,
    targets: &guide::Targets,
) -> Result<BTreeMap<Corner, (P, Q)>> {
    let eps = relative();
    let mut keys = BTreeMap::new();
    let mut paired = BTreeMap::new();
    for (
        &(i, j),
        Pivot {
            tip,
            center: o,
            forward,
            ..
        },
    ) in pivots
    {
        let l = &loops[i];
        let n = l.spans.len();
        let a = if *forward {
            (j + n - 1) % n
        } else {
            (j + 1) % n
        };
        // Never rotate a second contact about the disk centre.
        if targets.contains_key(&(i, a)) || pivots.contains_key(&(i, a)) {
            continue;
        }
        let Some([before, old, after]) = neighbours(l, a) else {
            continue;
        };
        let u = planar::sub(tip, o);
        let v = planar::sub(&old, o);
        let d2 = norm(&u);
        if d2.is_zero() {
            continue;
        }
        let mut r = planar::dot(&u, &v) / &d2;
        if !r.is_negative() {
            continue;
        }
        let min = norm(&planar::sub(&before, &old)).min(norm(&planar::sub(&after, &old)));
        if planar::cross2(&u, &v).pow(2) > &min * &d2 * &eps * &eps {
            continue;
        }
        let range = &eps / &Q::from_integer(4.into());
        if r.abs() > range {
            r = -simplest_between(r.abs() - &range, r.abs() + range)?;
        }
        let q = [0, 1].map(|h| &o[h] + &u[h] * &r);
        if norm(&planar::sub(&q, &old)) > &min * &eps * &eps {
            continue;
        }
        if paired.insert((i, a), (q, min)).is_some() {
            return Err("duplicate radial endpoint".into());
        }
        if keys.insert(o.clone(), (tip.clone(), d2)).is_some() {
            return Err("ambiguous disk seam".into());
        }
    }
    for (l, free) in loops.iter_mut().zip(generated(features)) {
        if !free {
            continue;
        }
        let Some((mid, _)) = disk(l) else {
            continue;
        };
        let Some((v, d)) = keys.get(&mid) else {
            continue;
        };
        let u0 = planar::sub(v, &mid);
        let u = if u0[0].abs() < u0[1].abs() {
            [u0[1].clone(), -u0[0].clone()]
        } else {
            u0
        };
        let radius = rational_sqrt(d).ok_or("non-rational circular phase")?;
        let c = u[0].abs() / &radius;
        let s = &u[1] * u[0].signum() / radius;
        turn(l, &mid, &c, &s)?;
    }
    Ok(paired)
}

pub(super) fn project(
    features: &[Feature],
    loops: &mut [Loop],
    frame: &Frame,
    targets: &guide::Targets,
    spread: bool,
) -> Result<Vec<TipChange>> {
    let exact = guide::exact(loops, targets)?;
    let mut changes = apply(loops, frame, exact)?;
    // Select any alternate phase before projecting a rounded
    // endpoint. A second projection could consume the budget twice.
    if spread {
        let turns = guide::rotations(targets);
        for (path, free) in loops.iter_mut().zip(generated(features)) {
            if !free {
                continue;
            }
            if let Some((mid, _)) = disk(path) {
                if let Some([x, y]) = turns.get(&mid) {
                    turn(path, &mid, x, y)?;
                }
            }
        }
    }
    let mut tips = detect(loops, targets)?;
    let mut updates = radial(features, loops, &tips, targets)?;
    if !spread && updates.is_empty() && !tips.is_empty() {
        // Avoid splits close to both ends of a quadrant. The rational
        // change of phase has no effect on a complete disk.
        for (path, free) in loops.iter_mut().zip(generated(features)) {
            if !free {
                continue;
            }
            if let Some((p, _)) = disk(path) {
                shift(path, &p)?;
            }
        }
        let rotated = detect(loops, targets)?;
        if tips.keys().ne(rotated.keys()) {
            return Err("unstable tip identity".into());
        }
        tips = rotated;
    }
    for (&key, pivot) in &tips {
        if updates
            .insert(key, (pivot.tip.clone(), pivot.local2.clone()))
            .is_some()
        {
            return Err("unresolved neighbouring tangencies".into());
        }
    }
    changes.extend(apply(loops, frame, updates)?);
    // Both ends can have moved, so retest every supporting half-space.
    for ((i, j), p) in tips {
        let [a, b, c] = neighbours(&loops[i], j).ok_or("lost straight carriers")?;
        let u = planar::sub(if p.forward { &c } else { &a }, &b);
        if !planar::dot(&u, &planar::sub(&b, &p.center)).is_positive() {
            return Err("adjusted line penetrates a disk".into());
        }
    }
    Ok(changes)
}

fn apply(
    loops: &mut [Loop],
    frame: &Frame,
    updates: BTreeMap<Corner, (P, Q)>,
) -> Result<Vec<TipChange>> {
    let mut changes = vec![];
    let physical = |p: &P| [0, 1].map(|d| &p[d] * &frame.unit + &frame.origin[d]);
    for ((i, j), (q, local)) in updates {
        let l = &mut loops[i];
        let k = (j + 1) % l.spans.len();
        let p = ends(&l.spans[j])[1].clone();
        if norm(&planar::sub(&q, &p)) > &local * relative().pow(2) {
            return Err("tip exceeds the local relative budget".into());
        }
        changes.push(TipChange {
            previous: l.spans[j].entity_id.clone(),
            next: l.spans[k].entity_id.clone(),
            from: physical(&p),
            to: physical(&q),
            local_mm2: &local * frame.unit.pow(2),
        });
        for (index, a) in [(j, 1), (k, 0)] {
            let h = &mut l.spans[index].controls[a];
            for d in 0..2 {
                h[d] = &q[d] * &h[2];
            }
        }
    }
    Ok(changes)
}
