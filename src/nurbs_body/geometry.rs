//! Exact boundary pieces and affine subface correspondence for preparation.

use super::*;
use crate::{
    exact::{
        bezier::Q,
        frame::{difference, PlanarFrame, Point3},
        projective::rational_tensor_equal,
    },
    incidence::Orientation,
};
use num_traits::{One, ToPrimitive, Zero};

pub(crate) fn stored(value: &Q) -> Result<Ratio, &'static str> {
    Ratio::new(
        value
            .numer()
            .to_i128()
            .ok_or("parameter numerator exceeds i128")?,
        value
            .denom()
            .to_i128()
            .ok_or("parameter denominator exceeds i128")?,
    )
}
pub(crate) fn q(value: Ratio) -> Q {
    Q::new(value.numerator().into(), value.denominator().into())
}

#[derive(Clone)]
pub(crate) struct FacePiece {
    pub region: BoundaryRegion,
    /// Boundary order 00, 10, 11, 01.
    pub corners: [Point3; 4],
    pub planar: Option<PlanarFrame>,
    pub affine: Option<PlanarFrame>,
}

fn piece(
    region: BoundaryRegion,
    degree: [usize; 2],
    controls: Vec<[Q; 4]>,
) -> Result<FacePiece, &'static str> {
    let [p, r] = degree;
    let corners = [0, p * (r + 1), (p + 1) * (r + 1) - 1, r]
        .map(|i| std::array::from_fn(|a| &controls[i][a] / &controls[i][3]));
    let frame = PlanarFrame::new(
        corners[0].clone(),
        difference(&corners[1], &corners[0]),
        difference(&corners[3], &corners[0]),
    )
    .ok();
    let linear = [0, 3, 1, 2].map(|i| {
        std::array::from_fn(|a| {
            if a == 3 {
                Q::one()
            } else {
                corners[i][a].clone()
            }
        })
    });
    let planar = frame
        .filter(|f| f.coordinates(&corners[2]).is_ok())
        .filter(|_| {
            rational_tensor_equal([p, r, 0], &controls, [1, 1, 0], &linear).unwrap_or(false)
        });
    let affine = planar
        .clone()
        .filter(|f| f.point(&[Q::one(), Q::one()]) == corners[2]);
    Ok(FacePiece {
        region,
        corners,
        planar,
        affine,
    })
}

pub(crate) fn pieces(parent: &NurbsVolume) -> Result<Vec<FacePiece>, &'static str> {
    let domain = parent.domain().map_err(|_| "invalid parent domain")?;
    let mut result = Vec::new();
    for cell in parent
        .extract_bezier()
        .map_err(|_| "parent extraction failed")?
    {
        for axis in 0..3 {
            let other: Vec<_> = (0..3).filter(|a| *a != axis).collect();
            for upper in [false, true] {
                if cell.domain[axis][usize::from(upper)] != domain[axis][usize::from(upper)] {
                    continue;
                }
                let degree = [cell.block.degrees[other[0]], cell.block.degrees[other[1]]];
                let mut controls = Vec::new();
                for i in 0..=degree[0] {
                    for j in 0..=degree[1] {
                        let mut at = [0; 3];
                        at[axis] = usize::from(upper) * cell.block.degrees[axis];
                        at[other[0]] = i;
                        at[other[1]] = j;
                        let h = cell.block.controls[(at[0] * (cell.block.degrees[1] + 1) + at[1])
                            * (cell.block.degrees[2] + 1)
                            + at[2]];
                        controls.push(h.map(|v| Q::from_integer(v.into())));
                    }
                }
                result.push(piece(
                    BoundaryRegion {
                        parent_id: parent.id.clone(),
                        axis,
                        upper,
                        domain: [cell.domain[other[0]], cell.domain[other[1]]],
                    },
                    degree,
                    controls,
                )?);
            }
        }
    }
    Ok(result)
}

pub(crate) fn corner_key(face: &FacePiece) -> [Point3; 4] {
    let mut key = face.corners.clone();
    key.sort();
    key
}

pub(crate) fn full_orientation(a: &FacePiece, b: &FacePiece) -> Option<Orientation> {
    quad_orientation(&a.corners, &b.corners)
}

pub(crate) fn quad_orientation<T: PartialEq>(a: &[T; 4], b: &[T; 4]) -> Option<Orientation> {
    let indices = [[0, 0], [1, 0], [1, 1], [0, 1]];
    for swap in [false, true] {
        for x in [false, true] {
            for y in [false, true] {
                let valid = indices.iter().enumerate().all(|(i, at)| {
                    let mut mapped = *at;
                    if x {
                        mapped[0] = 1 - mapped[0];
                    }
                    if y {
                        mapped[1] = 1 - mapped[1];
                    }
                    if swap {
                        mapped.swap(0, 1);
                    }
                    let j = indices.iter().position(|v| *v == mapped).unwrap();
                    a[i] == b[j]
                });
                if valid {
                    return Some(Orientation {
                        swap,
                        flip_first: x,
                        flip_second: y,
                    });
                }
            }
        }
    }
    None
}

pub(crate) fn opposed(a: &BoundaryRegion, b: &BoundaryRegion, o: Orientation) -> bool {
    (a.upper ^ (a.axis == 1)) != (b.upper ^ (b.axis == 1) ^ o.swap ^ o.flip_first ^ o.flip_second)
}

fn restricted(region: &BoundaryRegion, unit: &[[Q; 2]; 2]) -> Result<BoundaryRegion, &'static str> {
    let mut next = region.clone();
    for a in 0..2 {
        let lo = q(region.domain[a][0]);
        let span = q(region.domain[a][1]) - &lo;
        next.domain[a] = [
            stored(&(&lo + &span * &unit[a][0]))?,
            stored(&(&lo + &span * &unit[a][1]))?,
        ];
    }
    Ok(next)
}

/// A parameter rectangle overlap, only when both maps are affine and their
/// tensor axes correspond. General coplanar polygon intersections are not N2.
pub(crate) fn affine_overlap(
    a: &FacePiece,
    b: &FacePiece,
) -> Result<Option<VolumeInterface>, &'static str> {
    let (Some(frame), Some(_)) = (&a.affine, &b.affine) else {
        return Ok(None);
    };
    let Ok(offset) = frame.coordinates(&b.corners[0]) else {
        return Ok(None);
    };
    let Ok(first) = frame.coordinates(&b.corners[1]) else {
        return Ok(None);
    };
    let Ok(second) = frame.coordinates(&b.corners[3]) else {
        return Ok(None);
    };
    let columns = [
        std::array::from_fn::<_, 2, _>(|i| &first[i] - &offset[i]),
        std::array::from_fn::<_, 2, _>(|i| &second[i] - &offset[i]),
    ];
    let swap = if columns[0][1].is_zero() && columns[1][0].is_zero() {
        false
    } else if columns[0][0].is_zero() && columns[1][1].is_zero() {
        true
    } else {
        return Ok(None);
    };
    let mut ua: [[Q; 2]; 2] = std::array::from_fn(|_| [Q::zero(), Q::one()]);
    let mut ub = ua.clone();
    let mut flips = [false; 2];
    for i in 0..2 {
        let j = if swap { 1 - i } else { i };
        let scale = &columns[j][i];
        if scale.is_zero() {
            return Ok(None);
        }
        flips[i] = scale < &Q::zero();
        let end = &offset[i] + scale;
        let (lo, hi) = if flips[i] {
            (end, offset[i].clone())
        } else {
            (offset[i].clone(), end)
        };
        ua[i] = [lo.max(Q::zero()), hi.min(Q::one())];
        if ua[i][0] >= ua[i][1] {
            return Ok(None);
        }
        ub[j] = [
            (&ua[i][0] - &offset[i]) / scale,
            (&ua[i][1] - &offset[i]) / scale,
        ];
        if flips[i] {
            ub[j].swap(0, 1);
        }
    }
    Ok(Some(VolumeInterface {
        first: restricted(&a.region, &ua)?,
        second: restricted(&b.region, &ub)?,
        orientation: Orientation {
            swap,
            flip_first: flips[0],
            flip_second: flips[1],
        },
    }))
}

pub(crate) fn contains(outer: &BoundaryRegion, inner: &BoundaryRegion) -> bool {
    outer.parent_id == inner.parent_id
        && outer.axis == inner.axis
        && outer.upper == inner.upper
        && (0..2).all(|a| {
            q(outer.domain[a][0]) <= q(inner.domain[a][0])
                && q(outer.domain[a][1]) >= q(inner.domain[a][1])
        })
}
