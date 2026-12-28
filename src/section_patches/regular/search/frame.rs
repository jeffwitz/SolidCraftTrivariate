//! Do combinatorial searches in an intrinsic orientation and an integer
//! lattice. Dot and cross against the canonical side scale together.
//! No irrational length, axis snapping or approximate reconstruction.
use super::*;
use crate::exact::frame::PlanarFrame;
use num_bigint::BigInt;
use num_integer::Integer;

// A polygon has no authored seam. Anchor at the end of a longest feasible
// stock side; its outgoing wall fixes the transverse sweep for D8. Compare
// equal lengths by the complete oriented stock and hole geometry in the
// incoming wall frame. Only exact symmetry reaches the stable wall id.
fn anchored(input: &Sketch, wall: usize) -> (Sketch, Vec<P>) {
    let mut sketch = input.clone();
    let edge = &input.outer.spans[wall].controls;
    let origin = affine(&edge[0]);
    let axis = planar::sub(&affine(&edge[1]), &origin);
    let site = |s: &curved_skeleton::Span| {
        let d = planar::sub(&affine(&s.controls[0]), &origin);
        [planar::dot(&axis, &d), planar::cross2(&axis, &d)]
    };
    let mut key = Vec::new();
    let rotate = |l: &mut curved_skeleton::Loop, i: usize, key: &mut Vec<P>| {
        let count = l.spans.len();
        l.spans.rotate_left(i % count);
        key.extend(l.spans.iter().map(site));
        l.spans.rotate_left(1);
    };
    rotate(&mut sketch.outer, wall, &mut key);
    for op in &mut sketch.operations {
        let spans = &op.contour.spans;
        if spans.iter().any(|s| s.source.is_some() || s.corner_profile) {
            key.extend(spans.iter().map(site));
            continue;
        }
        let j = (0..spans.len())
            .min_by_key(|&j| site(&spans[j]))
            .expect("audited contour");
        rotate(&mut op.contour, j, &mut key);
    }
    (sketch, key)
}

pub(super) fn normalized(sketch: &Sketch) -> Result<(Sketch, PlanarFrame), &'static str> {
    if curves::present(sketch) {
        return Err("expected integer polygon sides");
    }
    for_search(sketch)
}

pub(super) fn for_search(sketch: &Sketch) -> Result<(Sketch, PlanarFrame), &'static str> {
    let sides = || {
        std::iter::once(&sketch.outer)
            .chain(sketch.operations.iter().map(|op| &op.contour))
            .flat_map(|l| &l.spans)
    };
    // Do not move an authored NURBS seam or a treated corner profile.
    if sketch
        .outer
        .spans
        .iter()
        .any(|s| s.source.is_some() || s.corner_profile)
        || (!curves::present(sketch) && sides().any(|s| s.source.is_some() || s.corner_profile))
    {
        return project(sketch.clone());
    }
    let spans = &sketch.outer.spans;
    let mut order: Vec<_> = spans
        .iter()
        .enumerate()
        .map(|(i, s)| {
            let e = planar::sub(&affine(&s.controls[1]), &affine(&s.controls[0]));
            (std::cmp::Reverse(planar::dot(&e, &e)), i)
        })
        .collect();
    order.sort();
    // An oblique wall can exceed the existing primitive lattice budget
    // although a shorter one fits. Never exclude the latter on length alone.
    // Keep every formerly usable frame ahead of *all* translated frames.
    // Never switch origin or reserve because a search or proof failed.
    for center in [false, true] {
        for group in order.chunk_by(|x, y| x.0 == y.0) {
            let mut best = None;
            for &(_, i) in group {
                let (oriented, key) = anchored(sketch, i);
                let mut candidate = project(oriented)?;
                if center {
                    recenter(&mut candidate.0, &mut candidate.1);
                }
                if curved_skeleton::choose_scale(&candidate.0).is_err() {
                    continue;
                }
                let rank = (key, &spans[i].entity_id);
                if best.as_ref().is_none_or(|(old, _)| &rank < old) {
                    best = Some((rank, candidate));
                }
            }
            if let Some((_, candidate)) = best {
                return Ok(candidate);
            }
        }
    }
    Err("curved_skeleton_extent_exceeds_planner_range")
}

fn controls(s: &mut Sketch) -> impl Iterator<Item = &mut crate::curved_skeleton::Span> {
    std::iter::once(&mut s.outer)
        .chain(s.operations.iter_mut().map(|op| &mut op.contour))
        .flat_map(|l| &mut l.spans)
}

/// Only the span endpoints supply the integer lattice; other controls may
/// have rational affine coordinates. Preserve all weights.
/// The integer midpoint minimizes the maximum magnitude on each axis;
/// for an odd width choose the lower midpoint. Only the origin changes.
fn recenter(sketch: &mut Sketch, frame: &mut PlanarFrame) {
    let shift: P = std::array::from_fn(|i| {
        let mut least = Q::zero();
        let mut greatest = Q::zero();
        for h in controls(sketch).flat_map(|s| &s.controls) {
            let x = &h[i] / &h[2];
            least = least.min(x.clone());
            greatest = greatest.max(x);
        }
        ((least + greatest) / BigInt::from(2)).floor()
    });
    frame.origin = frame.point(&shift);
    for h in controls(sketch).flat_map(|s| &mut s.controls) {
        for i in 0..2 {
            let delta = &shift[i] * &h[2];
            h[i] -= delta;
        }
    }
}

fn project(mut local: Sketch) -> Result<(Sketch, PlanarFrame), &'static str> {
    // Reserve planning is purely planar. The physical height is restored
    // only in the common volume proof, never quantized for the lattice.
    if local
        .operations
        .iter()
        .any(|op| op.add || !op.z[0].is_zero() || op.z[1] != local.height)
    {
        return Err("expected through removals");
    }
    local.height = Q::one();
    for op in &mut local.operations {
        op.z = unit();
    }
    let edge = &local.outer.spans[0].controls;
    let origin = affine(&edge[0]);
    let e = planar::sub(&affine(edge.last().ok_or("empty reference span")?), &origin);
    let rational = curves::present(&local);
    let mut gcd = BigInt::zero();
    let mut denominator = BigInt::one();
    for span in controls(&mut local) {
        for (i, h) in span.controls.iter_mut().enumerate() {
            let rel = planar::sub(&affine(h), &origin);
            let point = [planar::dot(&e, &rel), planar::cross2(&e, &rel)];
            // The ring, bridges and D8 require only the closed chain of
            // endpoints. Gauge reconciliation of a closed NURBS can insert
            // interior controls with unrelated denominators. Do not refine
            // the entire lattice to put those off-curve points on the grid.
            if i == 0 {
                for x in &point {
                    if !rational && !x.is_integer() {
                        return Err("non-integral polygon projection");
                    }
                    gcd = gcd.gcd(x.numer());
                    denominator = denominator.lcm(x.denom());
                }
            }
            let w = if rational { h[2].clone() } else { Q::one() };
            *h = [&point[0] * &w, &point[1] * &w, w];
        }
    }
    if gcd.is_zero() {
        return Err("degenerate reference edge");
    }
    let gcd = Q::new(gcd, denominator);
    for h in controls(&mut local).flat_map(|s| &mut s.controls) {
        h[0] /= &gcd;
        h[1] /= &gcd;
    }
    let unit = gcd / planar::dot(&e, &e);
    let [x, y] = e.map(|v| v * &unit);
    let [u, v] = origin;
    let frame = PlanarFrame::new(
        [u, v, Q::zero()],
        [x.clone(), y.clone(), Q::zero()],
        [-y, x, Q::zero()],
    )?;
    Ok((local, frame))
}

/// Encode only the selected pre- and post-insertion nets in world space.
/// Apply the complete linear map in homogeneous coordinates before storage.
pub(super) fn restore(
    frame: &PlanarFrame,
    height: &Q,
    body: &mut NurbsBody,
) -> Result<(), Failure> {
    for parent in &mut body.parents {
        let net = parent
            .controls
            .iter()
            .map(|h| {
                let [u, v, z, w] = h.map(|i| Q::from_integer(i.into()));
                let xy =
                    |i: usize| &frame.first[i] * &u + &frame.second[i] * &v + &frame.origin[i] * &w;
                [xy(0), xy(1), height * z, w]
            })
            .collect::<Vec<_>>();
        *parent = parent.replace_controls_exact(&net)?;
    }
    Ok(())
}
