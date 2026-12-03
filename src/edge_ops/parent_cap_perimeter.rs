//! A rectangular cap and all four mitres in one persistent tensor volume.
//! At each axial parameter the two transverse parameters cover one rectangle
//! affinely and bijectively. Its four sides move inwards by the same inset.
//! Heights are strictly ordered until the terminal contact, so the resulting
//! sections cover the target once. The limit on the inset keeps both widths
//! strictly positive. Each adjacent pair of sides meets on the same tensor
//! edge in the physical angle-bisector plane.
use super::{
    curved_band::unit_direction, curved_parent_edit::assign_wall_lineage_at,
    local_edge_span::apply::refusal, request::RequestFailure, RefusalCode,
};
use crate::{
    constraint_system::Ratio,
    exact::{bezier::Q, spline_tensor, vector::dot3_q},
    geometric_orientation_certificate::{
        certify_geometric_orientation, BoundarySide, InteriorOrientation,
    },
    incidence::BlockSide,
    nurbs_body::NurbsBody,
    nurbs_interface::BoundaryRegion,
    nurbs_volume::{NurbsVolume, NurbsVolumeError},
};
use num_traits::{One, ToPrimitive, Zero};
use std::collections::BTreeMap;

type R<T> = Result<T, RequestFailure>;
type Point = [Q; 3];
fn unsupported(reason: &'static str) -> RequestFailure {
    refusal(RefusalCode::UnsupportedEdgeClass, reason)
}
fn arithmetic() -> RequestFailure {
    refusal(
        RefusalCode::ArithmeticOverflow,
        "perimeter controls or contact knot exceed native storage",
    )
}
fn spline_error(e: NurbsVolumeError) -> RequestFailure {
    match e {
        NurbsVolumeError::CoefficientOverflow => arithmetic(),
        _ => refusal(
            RefusalCode::CertificateIndeterminate,
            format!("invalid native perimeter refinement: {e:?}"),
        ),
    }
}
fn point(h: [i64; 4]) -> Point {
    std::array::from_fn(|c| Q::new(h[c].into(), h[3].into()))
}
struct BoxFrame {
    origin: Point,
    unit: [Point; 3],
    widths: [Q; 3],
}
impl BoxFrame {
    fn from_parent(p: &NurbsVolume) -> R<Self> {
        if p.shape != [2; 3]
            || p.degrees != [1; 3]
            || p.domain().map_err(spline_error)? != [[Ratio::zero(), Ratio::one()]; 3]
            || p.controls.iter().any(|h| h[3] != p.controls[0][3])
        {
            return Err(unsupported(
                "complete perimeter requires an affine untrimmed cap support",
            ));
        }
        let origin = point(p.controls[0]);
        let direction: [Point; 3] = std::array::from_fn(|a| {
            let at = std::array::from_fn(|i| usize::from(a == i));
            let end = point(p.controls[spline_tensor::index(p.shape, at)]);
            std::array::from_fn(|c| &end[c] - &origin[c])
        });
        let mut unit: [Point; 3] = Default::default();
        let mut widths: [Q; 3] = Default::default();
        for a in 0..3 {
            if (0..a).any(|b| !dot3_q(&direction[a], &direction[b]).is_zero()) {
                return Err(unsupported("perimeter support axes must be orthogonal"));
            }
            (unit[a], widths[a]) = unit_direction(&direction[a])
                .map_err(|_| unsupported("perimeter support needs rational unit directions"))?;
        }
        // Confirm the entire tensor map, including the opposite corners.
        for i in 0..2 {
            for j in 0..2 {
                for k in 0..2 {
                    let at = [i, j, k];
                    let expected: Point = std::array::from_fn(|c| {
                        (0..3)
                            .filter(|a| at[*a] == 1)
                            .fold(origin[c].clone(), |v, a| v + &direction[a][c])
                    });
                    if expected != point(p.controls[spline_tensor::index(p.shape, at)]) {
                        return Err(unsupported(
                            "perimeter support must be an affine rectangular prism",
                        ));
                    }
                }
            }
        }
        Ok(Self {
            origin,
            unit,
            widths,
        })
    }

    fn check_clearance(&self, body: &NurbsBody, cap: &BlockSide) -> R<()> {
        // Unchanged volumes have positive weights. Separating their complete
        // control hulls at the protected back plane excludes any overlap.
        for p in body.parents.iter().filter(|p| p.id != cap.block) {
            for h in &p.controls {
                let v = point(*h);
                let coord = dot3_q(
                    &std::array::from_fn(|c| &v[c] - &self.origin[c]),
                    &self.unit[cap.axis],
                );
                if (cap.upper && coord > Q::zero()) || (!cap.upper && coord < self.widths[cap.axis])
                {
                    return Err(refusal(
                        RefusalCode::InteractionWithFeature,
                        "another volume enters the cap support",
                    ));
                }
            }
        }
        Ok(())
    }
}

fn edit_net(
    source: &NurbsVolume,
    frame: &BoxFrame,
    cap: &BlockSide,
    r: &Q,
    round: bool,
) -> R<(NurbsVolume, Ratio)> {
    let a = cap.axis;
    if r <= &Q::zero()
        || &frame.widths[a] <= r
        || (0..3).any(|b| b != a && frame.widths[b] <= r + r)
    {
        return Err(refusal(
            RefusalCode::SizeExceedsLocalLimit,
            "cap treatment exhausts the support depth or inset widths",
        ));
    }
    let fraction = r / &frame.widths[a];
    let u = if cap.upper {
        Q::one() - fraction
    } else {
        fraction
    };
    let knot = Ratio::new(
        u.numer().to_i128().ok_or_else(arithmetic)?,
        u.denom().to_i128().ok_or_else(arithmetic)?,
    )
    .map_err(|_| arithmetic())?;
    let degree = if round { 2 } else { 1 };
    let refined = source
        .elevate_degree(a, degree)
        .and_then(|p| p.insert_knot(a, knot, degree))
        .map_err(spline_error)?;
    let mut lattice: Vec<_> = refined
        .controls
        .iter()
        .map(|h| h.map(|x| Q::from_integer(x.into())))
        .collect();
    for i in 0..refined.shape[0] {
        for j in 0..refined.shape[1] {
            for k in 0..refined.shape[2] {
                let at = [i, j, k];
                let idx = spline_tensor::index(refined.shape, at);
                let depth = if cap.upper {
                    refined.shape[a] - 1 - at[a]
                } else {
                    at[a]
                };
                let h = &mut lattice[idx];
                if depth == 0 {
                    for c in 0..3 {
                        let shift = (0..3)
                            .filter(|b| *b != a)
                            .map(|b| {
                                if at[b] == 0 {
                                    &frame.unit[b][c] * r
                                } else {
                                    -&frame.unit[b][c] * r
                                }
                            })
                            .sum::<Q>();
                        let w = h[3].clone();
                        h[c] += shift * w;
                    }
                    // (1,1,2) from the wall to the cap is the rational
                    // quarter-circle parameterization in each normal plane.
                    if round {
                        for v in h {
                            *v *= Q::from_integer(2.into());
                        }
                    }
                } else if depth == 1 && round {
                    // The middle control is the original sharp corner.
                    let sign = if cap.upper { 1 } else { -1 };
                    for c in 0..3 {
                        let delta = &frame.unit[a][c] * r * Q::new(sign.into(), 2.into()) * &h[3];
                        h[c] += delta;
                    }
                }
            }
        }
    }
    Ok((
        refined
            .replace_controls_exact(&lattice)
            .map_err(spline_error)?,
        knot,
    ))
}

/// Combine two disjoint cap bands in the same source chart. Full contact-knot
/// multiplicity localizes each edit. Elevation and refinement keep the inherited
/// map exact; the new band is copied in its neighbour's homogeneous gauge.
fn combine(
    sharp: &NurbsVolume,
    current: &NurbsVolume,
    candidate: &NurbsVolume,
    cap: &BlockSide,
    knot: Ratio,
) -> R<NurbsVolume> {
    let a = cap.axis;
    let degree = current.degrees[a].max(candidate.degrees[a]);
    if (0..3)
        .filter(|b| *b != a)
        .any(|b| current.knots[b] != sharp.knots[b] || current.degrees[b] != sharp.degrees[b])
        || current.id != sharp.id
        || current.domain().map_err(spline_error)? != sharp.domain().map_err(spline_error)?
    {
        return Err(unsupported(
            "opposite perimeter requires a common transverse parent chart",
        ));
    }
    let mut breaks = current.knots[a].clone();
    breaks.push(knot);
    breaks.sort_by(Ratio::cmp_value);
    breaks.dedup();
    let refine = |p: &NurbsVolume| -> R<NurbsVolume> {
        let mut next = p.elevate_degree(a, degree).map_err(spline_error)?;
        for &u in &breaks {
            if u != Ratio::zero() && u != Ratio::one() {
                next = next.insert_knot(a, u, degree).map_err(spline_error)?;
            }
        }
        Ok(next)
    };
    let (old, new, original) = (refine(current)?, refine(candidate)?, refine(sharp)?);
    let at_contact = if cap.upper {
        old.shape[a] - 1 - degree
    } else {
        degree
    };
    // A previous break inside the band would introduce additional editable
    // spans. The two-band construction admits only disjoint interiors.
    let inner = if cap.upper {
        old.shape[a] - 1
    } else {
        degree + 1
    };
    if old.knots[a][inner] != knot {
        return Err(refusal(
            RefusalCode::SizeExceedsLocalLimit,
            "opposite perimeter treatments share an axial span",
        ));
    }
    let mut at = [0; 3];
    at[a] = at_contact;
    let sample = spline_tensor::index(old.shape, at);
    let gauge =
        |p: &NurbsVolume| Q::new(old.controls[sample][3].into(), p.controls[sample][3].into());
    let original_gauge = gauge(&original);
    let new_gauge = gauge(&new);
    let mut result = Vec::with_capacity(old.controls.len());
    for i in 0..old.shape[0] {
        for j in 0..old.shape[1] {
            for k in 0..old.shape[2] {
                let at = [i, j, k];
                let idx = spline_tensor::index(old.shape, at);
                let mut row = old.controls[idx].map(|v| Q::from_integer(v.into()));
                if (cap.upper && at[a] >= at_contact) || (!cap.upper && at[a] <= at_contact) {
                    let scaled = |p: &NurbsVolume, g: &Q| {
                        p.controls[idx].map(|v| Q::from_integer(v.into()) * g)
                    };
                    if row != scaled(&original, &original_gauge) {
                        return Err(refusal(
                            RefusalCode::InteractionWithFeature,
                            "cap band would overwrite a previous edit",
                        ));
                    }
                    let donor = scaled(&new, &new_gauge);
                    if at[a] == at_contact && donor != row {
                        return Err(refusal(
                            RefusalCode::CertificateNegative,
                            "new band changes its protected contact section",
                        ));
                    }
                    row = donor;
                }
                result.push(row);
            }
        }
    }
    old.replace_controls_exact(&result).map_err(spline_error)
}

fn certify(parent: &NurbsVolume, cap: &BlockSide, round: bool, opposite: bool) -> R<()> {
    for cell in parent.extract_bezier().map_err(spline_error)? {
        let cert = certify_geometric_orientation(cell.block.degrees, &cell.block.controls);
        if cert.orientation != InteriorOrientation::Positive {
            let code = if cert.orientation == InteriorOrientation::Negative {
                RefusalCode::CertificateNegative
            } else {
                RefusalCode::CertificateIndeterminate
            };
            return Err(refusal(
                code,
                format!(
                    "perimeter orientation on {:?}: {:?}",
                    cell.domain, cert.reason
                ),
            ));
        }
        let end = if cap.upper {
            Ratio::one()
        } else {
            Ratio::zero()
        };
        let on_cap = round && cell.domain[cap.axis][usize::from(cap.upper)] == end;
        let side = BoundarySide {
            axis: cap.axis,
            upper: cap.upper,
        };
        let expected = if on_cap {
            matches!(cert.singular_boundary.as_slice(), [zero] if zero.order == 1 && zero.sides == [side])
        } else {
            cert.singular_boundary.is_empty()
                || (opposite
                    && cell.domain[cap.axis][usize::from(!cap.upper)]
                        == if cap.upper {
                            Ratio::zero()
                        } else {
                            Ratio::one()
                        }
                    && matches!(cert.singular_boundary.as_slice(), [zero] if zero.order == 1 && zero.sides == [BoundarySide {axis: cap.axis,upper: !cap.upper}]))
        };
        if !expected {
            return Err(refusal(
                RefusalCode::CertificateIndeterminate,
                "unexpected perimeter boundary singularity",
            ));
        }
    }
    Ok(())
}

/// History is reconstructed in canonical order: splitting a wall preserves the
/// original row in place and appends the new blend region. Check that the row
/// the shared splitter will edit still has the sharp wall's lineage.
fn check_wall_region(
    source: &NurbsBody,
    current: &NurbsBody,
    cap: &BlockSide,
    axis: usize,
    upper: bool,
    split: Ratio,
) -> R<()> {
    let matches = |r: &&crate::nurbs_body::DesignBoundaryRegion| {
        r.region.parent_id == cap.block && r.region.axis == axis && r.region.upper == upper
    };
    let original = source
        .boundary_regions
        .iter()
        .find(matches)
        .ok_or_else(|| unsupported("missing source wall"))?;
    let wall = current
        .boundary_regions
        .iter()
        .find(matches)
        .ok_or_else(|| unsupported("missing current wall"))?;
    if wall.lineage != original.lineage || wall.feature != original.feature {
        return Err(refusal(
            RefusalCode::LineageUnavailable,
            "current perimeter wall has different design lineage",
        ));
    }
    let coordinate = (0..3)
        .filter(|b| *b != axis)
        .position(|b| b == cap.axis)
        .ok_or_else(|| unsupported("invalid wall axes"))?;
    let [lo, hi] = wall.region.domain[coordinate];
    let reaches_cap = if cap.upper {
        hi == Ratio::one()
    } else {
        lo == Ratio::zero()
    };
    if !reaches_cap || !(lo.cmp_value(&split).is_lt() && split.cmp_value(&hi).is_lt()) {
        return Err(refusal(
            RefusalCode::SizeExceedsLocalLimit,
            "opposite cap bands exhaust the available wall height",
        ));
    }
    Ok(())
}

pub(crate) fn construct_on(
    body: &NurbsBody,
    current: Option<&NurbsBody>,
    cap: &BlockSide,
    r: &Q,
    round: bool,
    op_id: &str,
    wall_chains: &BTreeMap<(usize, bool), String>,
) -> R<(NurbsBody, [Q; 3])> {
    let source = body.parent(&cap.block).map_err(unsupported)?;
    let frame = BoxFrame::from_parent(source)?;
    if cap.axis >= 3 {
        return Err(unsupported("invalid cap axis"));
    }
    for a in 0..3 {
        for upper in [false, true] {
            if a == cap.axis && upper != cap.upper {
                continue;
            }
            let whole = BoundaryRegion::whole(source, a, upper)
                .map_err(|_| unsupported("invalid parent side"))?;
            if !body.boundary_regions.iter().any(|row| row.region == whole) {
                return Err(unsupported(
                    "perimeter requires a whole exterior cap and all four exterior wall faces",
                ));
            }
            if a != cap.axis && !wall_chains.contains_key(&(a, upper)) {
                return Err(refusal(
                    RefusalCode::LineageUnavailable,
                    "missing wall in the selected perimeter",
                ));
            }
        }
    }
    frame.check_clearance(current.unwrap_or(body), cap)?;
    let (parent, split) = edit_net(source, &frame, cap, r, round)?;
    let parent = if let Some(previous) = current {
        for &(axis, upper) in wall_chains.keys() {
            check_wall_region(body, previous, cap, axis, upper, split)?;
        }
        combine(
            source,
            previous.parent(&cap.block).map_err(unsupported)?,
            &parent,
            cap,
            split,
        )?
    } else {
        parent
    };
    certify(&parent, cap, round, current.is_some())?;
    let mut next = current.unwrap_or(body).clone();
    let edited = next
        .parents
        .iter_mut()
        .find(|p| p.id == parent.id)
        .ok_or_else(|| unsupported("missing cap parent"))?;
    *edited = parent;
    for (&(axis, upper), id) in wall_chains {
        if axis >= 3 || axis == cap.axis {
            return Err(unsupported("non-wall member in cap selection"));
        }
        let wall = BlockSide {
            block: cap.block.clone(),
            axis,
            upper,
        };
        assign_wall_lineage_at(&mut next, &wall, cap, Some(split), op_id, id)?;
    }
    next.validate_structure()
        .and_then(|_| next.validate_interface_orientation())
        .map_err(|e| refusal(RefusalCode::CertificateNegative, e))?;
    Ok((next, frame.widths))
}
