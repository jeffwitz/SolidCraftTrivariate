//! Optional sketch-first rail construction. Keep every event, endpoint,
//! stock contact, support identity and exact line. Change only interior
//! handles of certified approximations, before any material is partitioned.
use super::*;

pub fn from_operations(input: &Json) -> Result<direct::Plan> {
    operations(input, Fit::Coupled)
}

pub fn plan(
    base: &Json,
    request: &TransverseProfileRequest,
    radius: Option<Q>,
) -> Result<direct::Plan> {
    if radius.as_ref().is_some_and(|r| !r.is_positive()) {
        return Err("mixed_round_radius");
    }
    build(base, request, radius, Fit::Coupled)
}

struct Span<'a> {
    branch: &'a Branch,
    opposite: Option<&'a Branch>,
    x: Graph,
    y: Graph,
    line: bool,
}

impl Span<'_> {
    fn accepts(&self, y: &Graph) -> Result<bool> {
        if self.y == *y {
            return Ok(true);
        }
        if self.line || self.y[0] != y[0] || self.y[3] != y[3] {
            return Ok(false);
        }
        match self.branch.check_coupled(&self.x, y) {
            Ok(()) => Ok(true),
            Err("crossing_refine") => Ok(false),
            Err(e) => Err(e),
        }
    }
}

// Fix the metric by the strictly increasing shared projection. C²
// requires scaled second differences of BOTH coordinates to agree.
fn ratio(a: &Span, b: &Span) -> Q {
    (&b.x[1] - &b.x[0]) / (&a.x[3] - &a.x[2])
}
fn second(a: &Graph, b: &Graph, scale: &Q) -> bool {
    (&a[3] - &a[2] - &a[2] + &a[1]) * scale * scale == &b[2] - &b[1] - &b[1] + &b[0]
}
// The height difference sets the speed of a taper between two prisms.
// A genuine corner on either rail also breaks that speed. Do not extend
// a smooth run across such a station on just the other wall.
fn thickness_break(a: &Span, b: &Span) -> bool {
    match (a.opposite, b.opposite) {
        (Some(l), Some(r)) if !std::ptr::eq(l, r) => l.continuation(r, &a.x[3]).is_none(),
        _ => false,
    }
}

fn smooth(a: &Span, b: &Span) -> bool {
    if thickness_break(a, b) {
        return false;
    }
    if !std::ptr::eq(a.branch, b.branch) && a.branch.continuation(b.branch, &a.x[3]).is_none() {
        return false;
    }
    let k = ratio(a, b);
    (&a.y[3] - &a.y[2]) * &k == &b.y[1] - &b.y[0]
        && second(&a.x, &b.x, &k)
        && second(&a.y, &b.y, &k)
}

// Clamp a maximal smooth run. Both outer derivatives remain fixed
// except for the side requesting a new physical slope.
fn fit(spans: &[Span], left: Option<&Q>, right: Option<&Q>) -> Vec<Graph> {
    let mut h = vec![Q::one()];
    let mut y = vec![spans[0].y[0].clone()];
    for (i, s) in spans.iter().enumerate() {
        y.extend_from_slice(&s.y[1..]);
        if i > 0 {
            h.push(&h[i - 1] * ratio(&spans[i - 1], s));
        }
    }
    if let Some(slope) = left {
        let x = &spans[0].x;
        y[1] = &y[0] + (&x[1] - &x[0]) * slope;
    }
    if let Some(slope) = right {
        let n = y.len() - 1;
        let x = &spans[spans.len() - 1].x;
        y[n - 1] = &y[n] - (&x[3] - &x[2]) * slope;
    }
    let out = direct::clamped(&y, &h);
    (0..spans.len())
        .map(|i| std::array::from_fn(|j| out[3 * i + j].clone()))
        .collect()
}

fn commit_if_proven(spans: &mut [Span], candidate: Vec<Graph>) -> Result<bool> {
    for (s, y) in spans.iter().zip(&candidate) {
        if !s.accepts(y)? {
            return Ok(false);
        }
    }
    for (s, y) in spans.iter_mut().zip(candidate) {
        s.y = y;
    }
    Ok(true)
}

// Keep all previously smooth interior knots. At a break try one C²
// interpolant first. Where the projection has unequal accelerations
// (or the enclosure fails), negotiate one common first derivative.
fn couple(spans: &mut [Span]) -> Result<()> {
    for i in 1..spans.len() {
        let (a, b) = (&spans[i - 1], &spans[i]);
        if a.x[3] != b.x[0] || a.y[3] != b.y[0] {
            return Err("mixed_disconnected_rail");
        }
        if thickness_break(a, b) || smooth(a, b) {
            continue;
        }
        let Some(slope) = a.branch.continuation(b.branch, &a.x[3]) else {
            continue;
        };
        let (mut l, mut r) = (i - 1, i + 1);
        while l > 0 && smooth(&spans[l - 1], &spans[l]) {
            l -= 1;
        }
        while r < spans.len() && smooth(&spans[r - 1], &spans[r]) {
            r += 1;
        }
        if second(&a.x, &b.x, &ratio(a, b)) {
            let candidate = fit(&spans[l..r], None, None);
            if commit_if_proven(&mut spans[l..r], candidate)? {
                continue;
            }
        }
        let (a, b) = (&spans[i - 1], &spans[i]);
        let left = (&a.y[3] - &a.y[2]) / (&a.x[3] - &a.x[2]);
        let right = (&b.y[1] - &b.y[0]) / (&b.x[1] - &b.x[0]);
        if left == right {
            continue;
        }
        let mean = (&left + &right) / Q::from_integer(2.into());
        for v in [slope, mean, left, right] {
            let mut candidate = fit(&spans[l..i], None, Some(&v));
            candidate.extend(fit(&spans[i..r], Some(&v), None));
            if commit_if_proven(&mut spans[l..r], candidate)? {
                break;
            }
        }
    }
    Ok(())
}

pub(super) fn reconcile(rows: &mut [Strip]) -> Result<()> {
    for wall in 0..2 {
        for side in 0..2 {
            let mut spans = Vec::new();
            for r in rows.iter() {
                let Some((branch, y)) = r.walls[wall].get(side) else {
                    continue;
                };
                let line = branch.affine_ordinates(&r.x).is_some();
                for j in (0..r.x.len() - 1).step_by(3) {
                    let cubic = |v: &[Q]| std::array::from_fn(|k| v[j + k].clone());
                    let x = cubic(&r.x);
                    if x.windows(2).any(|p| p[0] >= p[1]) {
                        return Err("mixed_nonpositive_speed");
                    }
                    spans.push(Span {
                        branch,
                        opposite: (wall == 1).then(|| r.walls[wall][1 - side].0),
                        x,
                        y: cubic(y),
                        line,
                    });
                }
            }
            couple(&mut spans)?;
            let mut rebuilt = spans.into_iter();
            for r in rows.iter_mut() {
                if let Some((_, y)) = r.walls[wall].get_mut(side) {
                    for j in (0..y.len() - 1).step_by(3) {
                        let s = rebuilt.next().ok_or("mixed_disconnected_rail")?;
                        y[j + 1..j + 3].clone_from_slice(&s.y[1..3]);
                    }
                }
            }
        }
    }
    Ok(())
}
