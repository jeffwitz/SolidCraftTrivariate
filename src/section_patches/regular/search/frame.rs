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
    let mut rotate = |l: &mut curved_skeleton::Loop, i: usize| {
        let count = l.spans.len();
        l.spans.rotate_left(i % count);
        key.extend(l.spans.iter().map(site));
        l.spans.rotate_left(1);
    };
    rotate(&mut sketch.outer, wall);
    for op in &mut sketch.operations {
        let spans = &op.contour.spans;
        let j = (0..spans.len())
            .min_by_key(|&j| site(&spans[j]))
            .expect("audited contour");
        rotate(&mut op.contour, j);
    }
    (sketch, key)
}

pub(super) fn normalized(sketch: &Sketch) -> Result<(Sketch, PlanarFrame), &'static str> {
    let sides = || {
        std::iter::once(&sketch.outer)
            .chain(sketch.operations.iter().map(|op| &op.contour))
            .flat_map(|l| &l.spans)
    };
    if sides().any(|s| !s.exact_line || s.controls.len() != 2) {
        return Err("expected integer polygon sides");
    }
    // Do not move an authored NURBS seam or a treated corner profile.
    if sides().any(|s| s.source.is_some() || s.corner_profile) {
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
    for group in order.chunk_by(|x, y| x.0 == y.0) {
        let mut best = None;
        for &(_, i) in group {
            let (oriented, key) = anchored(sketch, i);
            let candidate = project(oriented)?;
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
    Err("curved_skeleton_extent_exceeds_planner_range")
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
    let e = planar::sub(&affine(&edge[1]), &origin);
    let mut gcd = BigInt::zero();
    fn controls(s: &mut Sketch) -> impl Iterator<Item = &mut crate::curved_skeleton::Span> {
        std::iter::once(&mut s.outer)
            .chain(s.operations.iter_mut().map(|op| &mut op.contour))
            .flat_map(|l| &mut l.spans)
    }
    for span in controls(&mut local) {
        for h in &mut span.controls {
            let rel = planar::sub(&affine(h), &origin);
            let point = [planar::dot(&e, &rel), planar::cross2(&e, &rel)];
            for x in &point {
                if !x.is_integer() {
                    return Err("non-integral polygon projection");
                }
                gcd = gcd.gcd(x.numer());
            }
            *h = homogeneous(&point);
        }
    }
    if gcd.is_zero() {
        return Err("degenerate reference edge");
    }
    for h in controls(&mut local).flat_map(|s| &mut s.controls) {
        h[0] /= &gcd;
        h[1] /= &gcd;
    }
    let unit = Q::from_integer(gcd) / planar::dot(&e, &e);
    let [x, y] = e.map(|v| v * &unit);
    let [u, v] = origin;
    let frame = PlanarFrame::new(
        [u, v, Q::zero()],
        [x.clone(), y.clone(), Q::zero()],
        [-y, x, Q::zero()],
    )?;
    Ok((local, frame))
}

/// The unit prism and the refined body have the same material XY frame.
/// Change only XY and preserve all weights, parameters, and identities.
pub(super) fn change(frame: &PlanarFrame, b: &mut NurbsBody, local: bool) -> Result<(), Failure> {
    for p in &mut b.parents {
        let mut net = Vec::with_capacity(p.controls.len());
        for h in &p.controls {
            let [u, v, z, w] = h.map(|i| Q::from_integer(i.into()));
            let (x, y) = (u / &w, v / &w);
            let [x, y] = if local {
                frame
                    .coordinates(&[x, y, Q::zero()])
                    .map_err(Failure::Indeterminate)?
            } else {
                let [a, b, _] = frame.point(&[x, y]);
                [a, b]
            };
            net.push([x * &w, y * &w, z, w]);
        }
        *p = p.replace_controls_exact(&net)?;
    }
    Ok(())
}
