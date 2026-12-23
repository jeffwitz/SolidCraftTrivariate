//! Do combinatorial searches in an intrinsic orientation and an integer
//! lattice. Dot and cross against the first authored side scale together.
//! No irrational length, axis snapping or approximate reconstruction.
use super::*;
use crate::exact::frame::PlanarFrame;
use num_bigint::BigInt;
use num_integer::Integer;

pub(super) fn normalized(sketch: &Sketch) -> Result<(Sketch, PlanarFrame), &'static str> {
    let mut local = sketch.clone();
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
    let edge = &sketch.outer.spans[0].controls;
    let origin = affine(&edge[0]);
    let e = planar::sub(&affine(&edge[1]), &origin);
    let mut gcd = BigInt::zero();
    fn controls(s: &mut Sketch) -> impl Iterator<Item = &mut crate::curved_skeleton::Span> {
        std::iter::once(&mut s.outer)
            .chain(s.operations.iter_mut().map(|op| &mut op.contour))
            .flat_map(|l| &mut l.spans)
    }
    for span in controls(&mut local) {
        if !span.exact_line || span.controls.len() != 2 {
            return Err("expected integer polygon sides");
        }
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
