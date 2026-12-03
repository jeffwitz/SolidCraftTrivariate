//! A profiled wall in an existing radially ruled collar parent. The exterior's
//! rational axial map stays fixed while the inner wall acquires a contact knot.

use super::curved_band::{unit_direction, Curve};
use crate::bracket::BracketBlock;
use crate::constraint_system::Ratio;
use crate::exact::{
    bezier::{elevate, Q},
    spline_tensor as tensor,
    vector::dot3_q,
};
use crate::incidence::BlockSide;
use crate::nurbs_volume::NurbsVolume;
use num_traits::{One, ToPrimitive, Zero};

struct CollarFrame {
    curve_axis: usize,
    radial_axis: usize,
    axial_axis: usize,
    wall_upper: bool,
    cap_upper: bool,
}

impl CollarFrame {
    fn new(block: &BracketBlock, cap: &BlockSide, wall: &BlockSide) -> Result<Self, &'static str> {
        if cap.block != block.id
            || wall.block != block.id
            || cap.axis >= 3
            || wall.axis >= 3
            || cap.axis == wall.axis
            || block.degrees[wall.axis] != 1
            || !(1..=2).contains(&block.degrees[cap.axis])
        {
            return Err("unsupported curved collar axes or degree");
        }
        Ok(Self {
            curve_axis: 3 - cap.axis - wall.axis,
            radial_axis: wall.axis,
            axial_axis: cap.axis,
            wall_upper: wall.upper,
            cap_upper: cap.upper,
        })
    }

    /// The axial index increases from the protected base towards the edited cap.
    fn at(&self, shape: [usize; 3], s: usize, r: usize, t: usize) -> usize {
        let mut at = [0; 3];
        at[self.curve_axis] = s;
        at[self.radial_axis] = if self.wall_upper { 1 - r } else { r };
        at[self.axial_axis] = if self.cap_upper {
            t
        } else {
            shape[self.axial_axis] - 1 - t
        };
        tensor::index(shape, at)
    }
}

fn euclidean(h: &[Q; 4]) -> [Q; 3] {
    std::array::from_fn(|i| &h[i] / &h[3])
}

/// Preserve source parameter order when passing these curves to the offset operator.
pub(crate) fn contact_frame(
    block: &BracketBlock,
    cap: &BlockSide,
    wall: &BlockSide,
) -> Result<(Curve, Curve, [Q; 3]), &'static str> {
    let source = NurbsVolume::from_bezier(block).map_err(|_| "invalid collar parent")?;
    let frame = CollarFrame::new(block, cap, wall)?;
    let height = source.degrees[frame.axial_axis];
    let h = |s, r, t| {
        source.controls[frame.at(source.shape, s, r, t)].map(|n| Q::from_integer(n.into()))
    };
    let origin = euclidean(&h(0, 0, height));
    let bottom = euclidean(&h(0, 0, 0));
    let inward: [Q; 3] = std::array::from_fn(|a| &bottom[a] - &origin[a]);
    let (unit, _) = unit_direction(&inward).map_err(|_| "invalid axial direction")?;
    let mut rim = Vec::new();
    let mut back = Vec::new();
    for s in 0..source.shape[frame.curve_axis] {
        let top = h(s, 0, height);
        let xy = euclidean(&top);
        for r in 0..2 {
            for (t, reference) in [(height, &origin), (0, &bottom)] {
                let p = euclidean(&h(s, r, t));
                if !dot3_q(&unit, &std::array::from_fn(|a| &p[a] - &reference[a])).is_zero() {
                    return Err("nonplanar collar layer end");
                }
            }
        }
        for t in 0..=height {
            let at = h(s, 0, t);
            let d: [Q; 3] = std::array::from_fn(|a| &at[a] / &at[3] - &xy[a]);
            let z = dot3_q(&unit, &d);
            if (0..3).any(|a| d[a] != &z * &unit[a])
                || &at[3] * &h(0, 0, height)[3] != &top[3] * &h(0, 0, t)[3]
            {
                return Err("wall is not an orthogonal extrusion");
            }
        }
        rim.push(top);
        back.push(h(s, 1, height));
    }
    Ok((rim, back, inward))
}

/// Construct one candidate parent. The caller must certify orientation,
/// full shell coverage, ring seams and the certified physical offset.
#[cfg(test)]
pub(crate) fn treatment_parent(
    block: &BracketBlock,
    cap: &BlockSide,
    wall: &BlockSide,
    offset: &Curve,
    setback: &Q,
    fillet: bool,
) -> Result<NurbsVolume, &'static str> {
    treatment_parent_spans(
        block,
        cap,
        wall,
        &[([Q::zero(), Q::one()], offset)],
        setback,
        fillet,
    )
}

pub(crate) fn treatment_parent_spans(
    block: &BracketBlock,
    cap: &BlockSide,
    wall: &BlockSide,
    spans: &[([Q; 2], &Curve)],
    setback: &Q,
    fillet: bool,
) -> Result<NurbsVolume, &'static str> {
    let (rim, _, inward) = contact_frame(block, cap, wall)?;
    let (unit, length) = unit_direction(&inward).map_err(|_| "invalid axial direction")?;
    if setback <= &Q::zero() || setback > &length || spans.is_empty() {
        return Err("contact outside the axial support layer");
    }
    let frame = CollarFrame::new(block, cap, wall)?;
    let (base, offset) = contact_basis(block, &frame, &rim, spans)?;
    // When the wall contact reaches the base, the entire wall is the
    // meridian. A zero-height linear span would introduce a collapsed face.
    let full_height = setback == &length;
    let base = if full_height {
        base
    } else {
        base.insert_knot(frame.axial_axis, Ratio::new(1, 2)?, 2)
            .map_err(|_| "unable to insert the wall contact knot")?
    };
    let mut controls: Vec<_> = base
        .controls
        .iter()
        .map(|h| h.map(|n| Q::from_integer(n.into())))
        .collect();
    let origin = euclidean(&rim[0]);
    for s in 0..offset.len() {
        let base_i = frame.at(base.shape, s, 0, 0);
        let base_weight = controls[base_i][3].clone();
        let edge =
            euclidean(&controls[frame.at(base.shape, s, 0, base.shape[frame.axial_axis] - 1)]);
        let pc = euclidean(&offset[s]);
        if !dot3_q(&unit, &std::array::from_fn(|a| &pc[a] - &origin[a])).is_zero() {
            return Err("offset outside the cap plane");
        }
        let pw: [Q; 3] = std::array::from_fn(|a| &edge[a] + setback * &unit[a]);
        let bottom = euclidean(&controls[base_i]);
        let half_point = std::array::from_fn(|a| (&bottom[a] + &pw[a]) / Q::from_integer(2.into()));
        // Both profiles share the contact knot. The fillet uses the sharp edge
        // as its middle control and weights (1,1,2). The chamfer is the exact
        // degree elevation of the segment joining its two contacts.
        let (middle, end_weight) = if fillet {
            (edge, 2)
        } else {
            (
                std::array::from_fn(|a| (&pw[a] + &pc[a]) / Q::from_integer(2.into())),
                1,
            )
        };
        let rows = [(&half_point, 1), (&pw, 1), (&middle, 1), (&pc, end_weight)];
        let rows = if full_height { &rows[2..] } else { &rows[..] };
        for (i, &(p, w)) in rows.iter().enumerate() {
            let t = i + 1;
            let weight = &base_weight * Q::from_integer(w.into());
            controls[frame.at(base.shape, s, 0, t)] = std::array::from_fn(|a| {
                if a == 3 {
                    weight.clone()
                } else {
                    &p[a] * &weight
                }
            });
        }
    }
    base.replace_controls_exact(&controls)
        .map_err(|_| "edited collar controls exceed storage")
}

/// Enrich the single parent in its circumferential direction. Match every
/// restricted contact to the gauge of the source and verify exact seams
/// before sharing its endpoint in the C0 control net.
fn contact_basis(
    block: &BracketBlock,
    frame: &CollarFrame,
    rim: &Curve,
    spans: &[([Q; 2], &Curve)],
) -> Result<(NurbsVolume, Curve), &'static str> {
    let degree = spans
        .iter()
        .map(|(_, curve)| curve.len().saturating_sub(1))
        .max()
        .unwrap()
        .max(rim.len() - 1);
    let mut base = NurbsVolume::from_bezier(block)
        .and_then(|p| p.elevate_degree(frame.curve_axis, degree))
        .and_then(|p| p.elevate_degree(frame.axial_axis, 2))
        .map_err(|_| "unable to store refined collar parent")?;
    let mut offset = Vec::new();
    let mut previous = Q::zero();
    for (interval, curve) in spans {
        if interval[0] != previous
            || interval[1] <= previous
            || interval[1] > Q::one()
            || curve.len() < 2
        {
            return Err("invalid contact partition");
        }
        let reference = elevate(
            &crate::exact::bezier::restrict(rim, &interval[0], &interval[1])?,
            degree,
        )?;
        let piece = elevate(curve, degree)?;
        if piece[0][3] <= Q::zero() {
            return Err("invalid contact weight");
        }
        let factor = &reference[0][3] / &piece[0][3];
        for (i, (a, b)) in piece.iter().zip(reference).enumerate() {
            if a[3] <= Q::zero() || &a[3] * &factor != b[3] {
                return Err("source and contact curves need a common denominator");
            }
            let point = a.clone().map(|q| q * &factor);
            if i == 0 && !offset.is_empty() {
                if offset.last() != Some(&point) {
                    return Err("separated contact seam");
                }
            } else {
                offset.push(point);
            }
        }
        previous = interval[1].clone();
        if previous != Q::one() {
            let ratio = Ratio::new(
                previous
                    .numer()
                    .to_i128()
                    .ok_or("contact knot exceeds storage")?,
                previous
                    .denom()
                    .to_i128()
                    .ok_or("contact knot exceeds storage")?,
            )?;
            base = base
                .insert_knot(frame.curve_axis, ratio, degree)
                .map_err(|_| "unable to insert circumferential contact knot")?;
        }
    }
    if previous != Q::one() || offset.len() != base.shape[frame.curve_axis] {
        return Err("incomplete contact partition");
    }
    Ok((base, offset))
}

#[cfg(test)]
#[path = "curved_collar_parent_tests.rs"]
mod tests;
