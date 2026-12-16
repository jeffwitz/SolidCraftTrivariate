//! Prescribe material-normal motion only on picked sides. The other
//! incident wall supplies a zero right hand side, even at a reentrant end.
use super::contour::{cross, dot, q, sub, Kind, Piece, P};
use super::{BTreeMap, BTreeSet, One, Result, Signed, Zero, Q};
use crate::exact::polynomial::sqrt_enclosure;

mod graph;

#[derive(Default)]
pub(super) struct Motion {
    pub nodes: BTreeMap<P, P>,
    pub bounded: BTreeSet<P>,
    pub graph: super::contour::Fits,
}

type End<'a> = (bool, &'a Piece);

// Keep the directions exact for adjacency and sliding constraints. Rounded
// spline normals are used only for the subsequent certified fit.
fn direction(piece: &Piece, p: &P) -> Result<P> {
    match &piece.kind {
        Kind::ScaledLine(n) => Ok(n.clone()),
        Kind::Curve { controls, left } => {
            let [(a, ta), (_, tb)] = super::super::offset_fit::end_tangents(controls);
            let [x, y] = if *p == a { ta } else { tb };
            if x.is_zero() && y.is_zero() {
                return Err("partial_cap_stationary_end");
            }
            Ok(if *left { [-y, x] } else { [y, -x] })
        }
        _ => piece.normal_at(p),
    }
}

fn smooth(n: &P, m: &P) -> bool {
    cross(n, m).is_zero() && dot(n, m).is_positive()
}

fn straight(piece: &Piece) -> bool {
    matches!(piece.kind, Kind::Line(_) | Kind::ScaledLine(_))
}

fn displacement(p: &P, first: End<'_>, second: End<'_>, bits: usize) -> Result<(P, Q)> {
    if straight(first.1) && straight(second.1) {
        return endpoint(first, second, bits);
    }
    let ((_, a), (also, b)) = if first.0 {
        (first, second)
    } else {
        (second, first)
    };
    let n = direction(a, p)?;
    let m = direction(b, p)?;
    if also {
        if !smooth(&n, &m) {
            return Err("partial_cap_curve_corner");
        }
        // Match a concentric or straight row exactly before fitting a spline.
        let exact = if matches!(a.kind, Kind::Curve { .. }) {
            b
        } else {
            a
        };
        return Ok((exact.normal_at(p)?, Q::zero()));
    }
    if smooth(&n, &m) {
        return Err("partial_cap_tangent_stop");
    }
    if !straight(b) || !dot(&n, &m).is_zero() {
        return Err("partial_cap_curve_requires_radial_end");
    }
    // Motion must stay exactly on the untouched straight wall, including
    // when the supplied fitted normal has been rounded independently in x,y.
    let normal = a.normal_at(p)?;
    let scale = dot(&n, &normal) / dot(&n, &n);
    Ok((n.map(|v| v * &scale), Q::zero()))
}

fn equation((active, piece): End<'_>, bits: usize) -> Result<(&P, Q, Q)> {
    let kind = &piece.kind;
    let n = match kind {
        Kind::Line(n) | Kind::ScaledLine(n) => n,
        _ => return Err("partial_cap_requires_linear_outline"),
    };
    if !active {
        return Ok((n, Q::zero(), Q::zero()));
    }
    if matches!(kind, Kind::Line(_)) {
        return Ok((n, Q::one(), Q::zero()));
    }
    let (lo, hi) = sqrt_enclosure(&dot(n, n), bits)?;
    Ok((n, (&lo + &hi) / q(2), (hi - lo) / q(2)))
}

// Solve n.D = a and m.D = b. Apply the absolute inverse to the
// right-hand-side radii. Its L1 bound controls Euclidean displacement.
fn endpoint(first: End<'_>, second: End<'_>, bits: usize) -> Result<(P, Q)> {
    let (n, a, da) = equation(first, bits)?;
    let (m, b, db) = equation(second, bits)?;
    let det = cross(n, m);
    let norm = |v: &P| v[0].abs() + v[1].abs();
    if det.is_zero() {
        // A split of the same straight wall needs no tangential motion.
        if n != m || first.0 != second.0 {
            return Err("partial_cap_parallel_transition");
        }
        let square = dot(n, n);
        return Ok((
            [&n[0] * &a / &square, &n[1] * &a / &square],
            norm(n) * da / square,
        ));
    }
    let v = [
        (&a * &m[1] - &b * &n[1]) / &det,
        (&b * &n[0] - &a * &m[0]) / &det,
    ];
    Ok((v, (da * norm(m) + db * norm(n)) / det.abs()))
}

fn motion(ends: &BTreeMap<P, Vec<End<'_>>>, eps: &Q) -> Result<Motion> {
    // All fragments of a selected line must use the same normal distance.
    // Retry the entire contour at a common dyadic precision.
    for bits in [8, 12, 16, 20, 24, 32, 48, 64] {
        let mut result = Motion::default();
        let mut enough = true;
        for (p, incident) in ends {
            let &[first, second] = incident.as_slice() else {
                return Err("partial_cap_not_closed");
            };
            if let Some(d) = first
                .1
                .translation
                .as_ref()
                .or(second.1.translation.as_ref())
            {
                result.nodes.insert(p.clone(), d.clone());
                continue;
            }
            if !first.0 && !second.0 {
                continue;
            }
            let (d, error) = displacement(p, first, second, bits)?;
            if &error > eps {
                enough = false;
                break;
            }
            if !error.is_zero() {
                result.bounded.insert(p.clone());
            }
            result.nodes.insert(p.clone(), d);
        }
        if enough {
            return Ok(result);
        }
    }
    Err("partial_cap_direction_unproven")
}

// A vertical treatment separates two originally adjacent sketch entities.
// In each horizontal section intersect their two offset lines. Translate
// the whole stored profile by that intersection's displacement, including
// all fragments and weights. The two normal equations are linear, so
// successive cap laws add even when their meridians differ.
fn connect(pieces: &mut [Piece], ids: &[String], links: &[(String, [String; 2])]) -> Result<()> {
    for (profile, pair) in links {
        let mut ends = BTreeMap::<P, usize>::new();
        for p in pieces.iter().filter(|p| p.entity.as_ref() == Some(profile)) {
            for x in [&p.a, &p.b] {
                *ends.entry(x.clone()).or_default() += 1;
            }
        }
        if ends.values().filter(|&&n| n == 1).count() != 2 || ends.values().any(|&n| n > 2) {
            return Err("partial_cap_corner_chain");
        }
        let side = |id: &String| {
            let mut sides = pieces.iter().filter(|p| {
                p.entity.as_ref() == Some(id)
                    && [&p.a, &p.b].iter().any(|x| ends.get(*x) == Some(&1))
            });
            let p = sides.next().ok_or("partial_cap_corner_link")?;
            if sides.next().is_some() || !matches!(p.kind, Kind::Line(_)) {
                return Err("partial_cap_corner_directions");
            }
            Ok((ids.contains(id), p))
        };
        let (a, b) = (side(&pair[0])?, side(&pair[1])?);
        if cross(equation(a, 0)?.0, equation(b, 0)?.0).is_zero() {
            return Err("partial_cap_corner_directions");
        }
        let (d, error) = endpoint(a, b, 0)?;
        if !error.is_zero() {
            return Err("partial_cap_corner_directions");
        }
        for p in pieces
            .iter_mut()
            .filter(|p| p.entity.as_ref() == Some(profile))
        {
            p.translation = Some(d.clone());
        }
    }
    Ok(())
}

pub(super) fn select(
    pieces: &mut Vec<Piece>,
    ids: &[String],
    width: &Q,
    eps: &Q,
    links: &[(String, [String; 2])],
) -> Result<Motion> {
    connect(pieces, ids, links)?;
    let mut found = BTreeSet::new();
    let mut ends: BTreeMap<P, Vec<End<'_>>> = BTreeMap::new();
    for piece in pieces.iter() {
        let id = piece.entity.as_ref().ok_or("partial_cap_missing_lineage")?;
        let active = ids.contains(id);
        if active {
            found.insert(id);
        }
        for p in [&piece.a, &piece.b] {
            ends.entry(p.clone()).or_default().push((active, piece));
        }
    }
    if !found.into_iter().eq(ids.iter()) {
        return Err("partial_cap_unknown_edge");
    }
    let mut result = match motion(&ends, eps) {
        Err("partial_cap_curve_requires_radial_end") => graph::fit(pieces, &ends, ids, width, eps)?,
        other => other?,
    };
    if !links.is_empty() {
        slide_splits(&mut result, &ends, width)?;
    }
    let zero = [Q::zero(), Q::zero()];
    // Edge length in its original direction is affine in the profile
    // offset, which ranges from zero to width for both admitted laws.
    for piece in pieces.iter() {
        let u = result.nodes.get(&piece.a).unwrap_or(&zero);
        let v = result.nodes.get(&piece.b).unwrap_or(&zero);
        if u != v {
            let d = sub(&piece.b, &piece.a);
            if !(dot(&d, &d) + width * dot(&d, &sub(v, u))).is_positive() {
                return Err("partial_cap_endpoint_collision");
            }
        }
    }
    pieces.retain(|p| {
        p.translation.is_some() || p.entity.as_ref().is_some_and(|id| ids.contains(id))
    });
    Ok(result)
}

// A partition point is free to slide on an untouched straight design
// edge. Extend the tangential motion past short spans only, stopping at
// the first span which can absorb it. Never move a design corner.
fn slide_splits(motion: &mut Motion, ends: &BTreeMap<P, Vec<End<'_>>>, width: &Q) -> Result<()> {
    let mut pending = motion.nodes.keys().cloned().collect::<Vec<_>>();
    while let Some(p) = pending.pop() {
        for &(selected, piece) in &ends[&p] {
            if selected || piece.translation.is_some() || !straight(piece) {
                continue;
            }
            let other = if p == piece.a { &piece.b } else { &piece.a };
            if motion.nodes.contains_key(other) {
                continue;
            }
            let d = sub(other, &p);
            let shift = &motion.nodes[&p];
            if !cross(&d, shift).is_zero() || dot(&d, &d) > width * dot(&d, shift) {
                continue;
            }
            let [(_, a), (_, b)] = ends[other].as_slice() else {
                return Err("partial_cap_not_closed");
            };
            if a.entity != b.entity
                || !straight(a)
                || !straight(b)
                || !smooth(&direction(a, other)?, &direction(b, other)?)
            {
                return Err("partial_cap_endpoint_collision");
            }
            motion.nodes.insert(other.clone(), shift.clone());
            pending.push(other.clone());
        }
    }
    Ok(())
}

pub(in crate::section_patches) fn expand_chain(
    body: &super::NurbsBody,
    selection: &super::NativeCapSelection,
    picks: &[String],
    tangent: bool,
    links: &[(String, [String; 2])],
) -> Result<Vec<String>> {
    let pieces = super::treated_pieces(body, &selection.wall_feature, selection.upper)?;
    chain(&pieces, picks, tangent, links)
}

/// Follow a picked edge across smooth span joints. An explicit tangent
/// chain can cross authored curve boundaries. Even a strict pick follows
/// adjacent spans emitted by sketch_input::contour for a single curve.
fn chain(
    pieces: &[Piece],
    picks: &[String],
    tangent: bool,
    generated: &[(String, [String; 2])],
) -> Result<Vec<String>> {
    let mut ends: BTreeMap<&P, Vec<&Piece>> = BTreeMap::new();
    for piece in pieces {
        for p in [&piece.a, &piece.b] {
            ends.entry(p).or_default().push(piece);
        }
    }
    let mut links = BTreeMap::<&str, Vec<&str>>::new();
    for (p, sides) in ends {
        let &[a, b] = sides.as_slice() else {
            return Err("partial_cap_not_closed");
        };
        let (Some(i), Some(j)) = (a.entity.as_deref(), b.entity.as_deref()) else {
            continue;
        };
        if i == j
            || generated.iter().any(|(id, _)| id == i || id == j)
            || (!tangent && !same_curve(i, j))
        {
            continue;
        }
        if smooth(&direction(a, p)?, &direction(b, p)?) {
            links.entry(i).or_default().push(j);
            links.entry(j).or_default().push(i);
        }
    }
    let mut queue = picks.to_vec();
    let mut seen = BTreeSet::new();
    while let Some(id) = queue.pop() {
        if seen.contains(&id) {
            continue;
        }
        if let Some(neighbors) = links.get(id.as_str()) {
            queue.extend(neighbors.iter().map(|x| x.to_string()));
        }
        seen.insert(id);
    }
    Ok(seen.into_iter().collect())
}

fn same_curve(a: &str, b: &str) -> bool {
    fn source(id: &str) -> Option<&str> {
        let (base, index) = id.rsplit_once('#')?;
        (!base.is_empty() && index.parse::<usize>().ok()? > 0).then_some(base)
    }
    matches!((source(a),source(b)),(Some(i),Some(j)) if i==j)
}
