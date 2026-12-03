//! Open straight perimeter crease with two perpendicular, untreated end faces.
//! Only the outer radial row is edited. In the two terminal parents the shared
//! endpoint column is copied; the remainder of either planar end stays planar.
//!
//! Coverage follows by oriented degree. The selected columns have a common
//! meridian and independent strictly monotone rail parameter, so their image
//! traverses the cylinder or bevel strip once. All other displaced exterior
//! patches lie in the cap, wall, or perpendicular end planes. Their boundaries
//! are the oriented seams of that same strip or the retained source edges.
//! Compared with the analytical cut, the difference on each such plane is
//! a compact 2-cycle in the plane, hence has zero planar multiplicity.
//! Exact interface cancellation leaves precisely the cut solid's exterior
//! chain. The source clearance test excludes further material boundaries in
//! the strip. Positive Jacobians and regular interior interfaces then give one
//! preimage in the remaining material and zero in the removed material.
use super::{
    curved_band::unit_direction,
    curved_cap,
    curved_parent_edit::assign_wall_lineage,
    curved_volume::report_interval,
    local_edge_span::apply::{existing_treatment_ids, next_operation_id, refusal},
    request::{design_face_name, RequestFailure},
    *,
};
use crate::{
    constraint_system::Ratio,
    exact::{
        bezier::Q,
        integration::pi_interval,
        spline_tensor,
        vector::{cross3_q, dot3_q},
    },
    incidence::BlockSide,
    nurbs_body::{DesignBoundaryRegion, NurbsBody},
    nurbs_volume::NurbsVolume,
};
use num_traits::{One, Signed, Zero};
use std::collections::{BTreeMap, BTreeSet};
mod adjacent;

type R<T> = Result<T, RequestFailure>;
type P = [Q; 3];
fn no(s: &'static str) -> RequestFailure {
    refusal(RefusalCode::UnsupportedEdgeClass, s)
}
fn point(h: [i64; 4]) -> P {
    std::array::from_fn(|a| Q::new(h[a].into(), h[3].into()))
}
fn sub(a: &P, b: &P) -> P {
    std::array::from_fn(|k| &a[k] - &b[k])
}
fn name(row: &DesignBoundaryRegion) -> Option<String> {
    let role = row.lineage.field("role").ok()?.text().ok()?;
    Some(design_face_name(
        row.lineage.field("operation_id").ok()?.text().ok()?,
        role,
        row.lineage
            .field("sketch_entity_id")
            .ok()
            .and_then(|v| v.text().ok()),
    ))
}
fn whole(row: &DesignBoundaryRegion) -> bool {
    row.region.domain == [[Ratio::zero(), Ratio::one()]; 2]
}
fn side(row: &DesignBoundaryRegion) -> BlockSide {
    BlockSide {
        block: row.region.parent_id.clone(),
        axis: row.region.axis,
        upper: row.region.upper,
    }
}

#[derive(Clone)]
struct Sector {
    cap: BlockSide,
    wall: BlockSide,
    run: usize,
}
impl Sector {
    fn at(&self, p: &NurbsVolume, s: usize, t: usize, outer: bool) -> usize {
        let mut a = [0; 3];
        a[self.run] = s;
        a[self.wall.axis] = usize::from(if outer {
            self.wall.upper
        } else {
            !self.wall.upper
        });
        a[self.cap.axis] = if self.cap.upper {
            p.shape[self.cap.axis] - 1 - t
        } else {
            t
        };
        spline_tensor::index(p.shape, a)
    }
    fn check_layout(&self, p: &NurbsVolume) -> R<()> {
        if self.wall.axis == self.cap.axis
            || p.shape[self.wall.axis] != 2
            || p.shape[self.run] != p.degrees[self.run] + 1
            || p.degrees[self.cap.axis] > 2
        {
            return Err(no("perimeter requires a single radially ruled sector"));
        }
        Ok(())
    }
    fn refined(&self, p: &NurbsVolume) -> R<NurbsVolume> {
        self.check_layout(p)?;
        let p = p
            .elevate_degree(self.cap.axis, 2)
            .and_then(|p| p.insert_knot(self.cap.axis, Ratio::new(1, 2).unwrap(), 2))
            .map_err(|_| no("unable to prepare the axial contact span"))?;
        if p.shape[self.cap.axis] != 5 {
            return Err(no("additional axial knots in the perimeter layer"));
        }
        Ok(p)
    }
}
struct Frame {
    origin: P,
    x: P,
    y: P,
    z: P,
    depth: Q,
    lo: Q,
    hi: Q,
}
impl Frame {
    fn coords(&self, p: &P) -> P {
        let v = sub(p, &self.origin);
        [
            dot3_q(&self.x, &v),
            dot3_q(&self.y, &v),
            dot3_q(&self.z, &v),
        ]
    }
}
fn sectors(body: &NurbsBody, cap: &str) -> R<BTreeMap<String, Sector>> {
    let mut out = BTreeMap::new();
    for c in body
        .boundary_regions
        .iter()
        .filter(|r| name(r).as_deref() == Some(cap) && whole(r))
    {
        let mut sides = body.boundary_regions.iter().filter(|r| {
            r.region.parent_id == c.region.parent_id
                && r.lineage.field("role").and_then(Json::text) == Ok("lateral")
                && whole(r)
        });
        let Some(w) = sides.next() else { continue };
        if sides.next().is_some() || w.region.axis == c.region.axis {
            continue;
        }
        let info = Sector {
            cap: side(c),
            wall: side(w),
            run: 3 - c.region.axis - w.region.axis,
        };
        out.insert(c.region.parent_id.clone(), info);
    }
    Ok(out)
}

fn frame(body: &NurbsBody, all: &BTreeMap<String, Sector>, ids: &BTreeSet<String>) -> R<Frame> {
    let first = ids
        .first()
        .ok_or_else(|| no("missing selected exterior edge"))?;
    let sec = &all[first];
    let p = body.parent(first).map_err(no)?;
    sec.check_layout(p)?;
    let at = |s, t, outer| point(p.controls[sec.at(p, s, t, outer)]);
    let origin = at(0, 0, true);
    let (x, _) = unit_direction(&sub(&at(p.shape[sec.run] - 1, 0, true), &origin))
        .map_err(|_| no("non-rational rail frame"))?;
    let (z, depth) = unit_direction(&sub(&at(0, p.shape[sec.cap.axis] - 1, true), &origin))
        .map_err(|_| no("non-rational extrusion frame"))?;
    if !dot3_q(&x, &z).is_zero() {
        return Err(no("exterior rail is not orthogonal to the layer"));
    }
    let mut y = cross3_q(&z, &x);
    if dot3_q(&sub(&at(0, 0, false), &origin), &y).is_negative() {
        y = y.map(|a| -a)
    }
    let mut f = Frame {
        origin,
        x,
        y,
        z,
        depth,
        lo: Q::zero(),
        hi: Q::zero(),
    };
    let mut intervals = vec![];
    for id in ids {
        let sec = &all[id];
        let p = body.parent(id).map_err(no)?;
        sec.check_layout(p)?;
        let mut ab = vec![];
        for s in 0..p.shape[sec.run] {
            let [x, y, z] = f.coords(&point(p.controls[sec.at(p, s, 0, true)]));
            if !y.is_zero() || !z.is_zero() {
                return Err(no("selected exterior rail is not straight"));
            }
            ab.push(x)
        }
        if ab[0] > ab[ab.len() - 1] {
            ab.reverse()
        }
        if !ab.windows(2).all(|s| s[0] < s[1]) {
            return Err(no("selected rail is not strictly monotone"));
        }
        intervals.push((ab[0].clone(), ab[ab.len() - 1].clone()));
    }
    intervals.sort();
    if !intervals.windows(2).all(|s| s[0].1 == s[1].0) {
        return Err(no("perimeter edge is not one connected chain"));
    }
    f.lo = intervals[0].0.clone();
    f.hi = intervals.last().unwrap().1.clone();
    Ok(f)
}

// Convex hulls of the stored nets certify clearance. Except for the selected
// wall, the cap and its two end planes, no boundary may enter the removed
// strip. This includes any preceding edit on the opposite side of a parent.
fn certify_strip(
    b: &NurbsBody,
    f: &Frame,
    cap: &str,
    wall: &str,
    size: &Q,
    joint: Option<&adjacent::Joint>,
    all: &BTreeMap<String, Sector>,
) -> R<()> {
    for p in &b.parents {
        for h in &p.controls {
            let coords = f.coords(&point(*h));
            if joint.is_some_and(|j| !j.material(f, &coords)) {
                return Err(no("source extends into the preceding bevel exclusion"));
            }
            let [x, y, z] = coords;
            if x < f.lo || x > f.hi || y.is_negative() || z.is_negative() {
                return Err(no(
                    "selected rail does not span the two supporting end planes",
                ));
            }
        }
    }
    for r in &b.boundary_regions {
        let p = b.parent(&r.region.parent_id).map_err(no)?;
        let stride = p.shape[r.region.axis + 1..].iter().product::<usize>();
        let end = if r.region.upper {
            p.shape[r.region.axis] - 1
        } else {
            0
        };
        let pts: Vec<_> = p
            .controls
            .iter()
            .enumerate()
            .filter(|(i, _)| (i / stride) % p.shape[r.region.axis] == end)
            .map(|(_, h)| f.coords(&point(*h)))
            .collect();
        if pts.iter().all(|p| p[1] >= *size)
            || pts.iter().all(|p| p[2] >= *size)
            || pts.iter().all(|p| p[0] == f.lo)
            || pts.iter().all(|p| p[0] == f.hi)
        {
            continue;
        }
        if joint.is_some_and(|j| j.supports_face(f, r, b, all)) {
            continue;
        }
        let key = name(r);
        if key.as_deref() == Some(cap) && pts.iter().all(|p| p[2].is_zero()) {
            continue;
        }
        if key.as_deref() == Some(wall) && pts.iter().all(|p| p[1].is_zero()) {
            continue;
        }
        return Err(refusal(
            RefusalCode::InteractionWithFeature,
            "another boundary enters the exterior treatment strip",
        ));
    }
    Ok(())
}

// The cut meridian has a common axial parameter on the entire straight rail.
// The terminal side is an end plane; its endpoint column is the very same
// meridian, in the local parameter orientation of its parent.
fn edit(
    p: &NurbsVolume,
    s: &Sector,
    f: &Frame,
    selected: bool,
    size: &Q,
    fillet: bool,
) -> R<Option<NurbsVolume>> {
    let p = s.refined(p)?;
    let mut net: Vec<_> = p
        .controls
        .iter()
        .map(|h| h.map(|c| Q::from_integer(c.into())))
        .collect();
    let mut changed = false;
    for i in 0..p.shape[s.run] {
        let ix = |k| s.at(&p, i, k, true);
        let edge = point(p.controls[ix(0)]);
        let [x, y, z] = f.coords(&edge);
        if !selected && !(y.is_zero() && z.is_zero() && (x == f.lo || x == f.hi)) {
            continue;
        }
        if !selected {
            if i != 0 && i != p.shape[s.run] - 1 {
                return Err(no(
                    "end wall intersects the crease inside its parameter range",
                ));
            }
            if !(0..p.shape[s.run])
                .all(|k| (0..5).all(|t| f.coords(&point(p.controls[s.at(&p, k, t, true)]))[0] == x))
            {
                return Err(no("the neighbor is not a perpendicular planar end wall"));
            }
        }
        let w = p.controls[ix(0)][3];
        for t in 0..5 {
            let pt = point(p.controls[ix(t)]);
            let h = &f.depth * Q::new(t.into(), 4.into());
            if p.controls[ix(t)][3] != w || (0..3).any(|a| pt[a] != &edge[a] + &h * &f.z[a]) {
                return Err(no(
                    "selected outer wall is not an unedited straight extrusion",
                ));
            }
        }
        let half = Q::new(1.into(), 2.into());
        let zero = Q::zero();
        let mid = if fillet { zero.clone() } else { size * &half };
        let rows = [
            (size.clone(), zero, if fillet { 2 } else { 1 }),
            (mid.clone(), mid, 1),
            (Q::zero(), size.clone(), 1),
            (Q::zero(), (size + &f.depth) * &half, 1),
        ];
        for (t, (y, z, m)) in rows.into_iter().enumerate() {
            let w = Q::from_integer(w.into()) * Q::from_integer(m.into());
            net[ix(t)] = std::array::from_fn(|a| {
                if a == 3 {
                    w.clone()
                } else {
                    (&edge[a] + &y * &f.y[a] + &z * &f.z[a]) * &w
                }
            });
        }
        changed = true;
    }
    if !changed {
        return Ok(None);
    }
    p.replace_controls_exact(&net).map(Some).map_err(|_| {
        refusal(
            RefusalCode::ArithmeticOverflow,
            "exterior contact exceeds native storage",
        )
    })
}

fn perimeter_keys(target: &SelectionTarget) -> Option<(&str, &str)> {
    let SelectionTarget::Edge {
        adjacent_design_faces,
        piece_index: 0,
    } = target
    else {
        return None;
    };
    let role = |s: &str| {
        crate::json::parse(s)
            .ok()?
            .items()
            .ok()?
            .get(1)?
            .text()
            .ok()
            .map(str::to_owned)
    };
    let cap = adjacent_design_faces
        .iter()
        .find(|k| matches!(role(k).as_deref(), Some("cap_start" | "cap_end")))?;
    let wall = adjacent_design_faces
        .iter()
        .find(|k| role(k).as_deref() == Some("lateral"))?;
    Some((cap, wall))
}

// Before the first parent edit, also verify that the selected wall is the
// outer row of a through-opening sector. Other legacy cap operators keep
// their original admission and history.
pub(crate) fn try_initial(
    request: &EdgeTreatmentRequest,
) -> Option<R<(NurbsBody, ConstructionReport)>> {
    perimeter_keys(&request.selection.target)?;
    if !request
        .operand
        .field("design_faces")
        .ok()?
        .items()
        .ok()?
        .iter()
        .any(|r| {
            r.field("lineage")
                .and_then(|l| l.field("role"))
                .and_then(Json::text)
                == Ok("through_wall")
        })
    {
        return None;
    }
    let baseline = match NurbsBody::from_legacy(&request.operand) {
        Ok(body) => body,
        Err(_) => return None,
    };
    try_construct_on(request, None, &baseline)
}

pub(crate) fn try_construct_on(
    request: &EdgeTreatmentRequest,
    current: Option<&NurbsBody>,
    baseline: &NurbsBody,
) -> Option<R<(NurbsBody, ConstructionReport)>> {
    let (cap, wall) = perimeter_keys(&request.selection.target)?;
    if current.is_none() {
        let layout = match sectors(baseline, cap) {
            Ok(layout) => layout,
            Err(e) => return Some(Err(e)),
        };
        let radial = baseline.boundary_regions.iter().any(|r| {
            name(r).as_deref() == Some(wall)
                && whole(r)
                && layout.get(&r.region.parent_id).is_some_and(|s| {
                    s.wall == side(r)
                        && baseline.boundary_regions.iter().any(|inner| {
                            inner.region.parent_id == r.region.parent_id
                                && inner.region.axis == r.region.axis
                                && inner.region.upper != r.region.upper
                                && whole(inner)
                                && inner.lineage.field("role").and_then(Json::text)
                                    == Ok("through_wall")
                        })
                })
        });
        if !radial {
            return None;
        }
    }
    let body = current.unwrap_or(baseline);
    Some(construct(request, body, cap, wall, baseline))
}

fn construct(
    request: &EdgeTreatmentRequest,
    source: &NurbsBody,
    cap: &str,
    wall: &str,
    baseline: &NurbsBody,
) -> R<(NurbsBody, ConstructionReport)> {
    let (size, fillet, _) = curved_cap::operation_parameters(request)?;
    let all = sectors(source, cap)?;
    let ids: BTreeSet<_> = source
        .boundary_regions
        .iter()
        .filter(|r| {
            name(r).as_deref() == Some(wall)
                && whole(r)
                && all
                    .get(&r.region.parent_id)
                    .is_some_and(|s| s.wall == side(r))
        })
        .map(|r| r.region.parent_id.clone())
        .collect();
    let adjacent = adjacent::trimmed(source, &all, &ids)?;
    let (all, f, joint) = if adjacent {
        if fillet {
            return Err(no("rounding a neighboring bevel junction is not qualified"));
        }
        let layout = sectors(baseline, cap)?;
        if !ids.iter().all(|id| layout.contains_key(id)) {
            return Err(no("missing source exterior sector"));
        }
        let f = frame(baseline, &layout, &ids)?;
        let joint = adjacent::Joint::detect(source, &layout, &ids, &f, &size)?;
        (layout, f, Some(joint))
    } else {
        let f = frame(source, &all, &ids)?;
        (all, f, None)
    };
    if size >= f.depth {
        return Err(refusal(
            RefusalCode::SizeExceedsLocalLimit,
            "exterior contact reaches the far layer interface",
        ));
    }
    certify_strip(source, &f, cap, wall, &size, joint.as_ref(), &all)?;
    let mut body = source.clone();
    let mut used: BTreeSet<_> = existing_treatment_ids(&request.operand)
        .into_iter()
        .collect();
    for face in &body.boundary_regions {
        used.insert(
            face.lineage
                .field("operation_id")
                .and_then(Json::text)
                .map_err(no)?
                .into(),
        );
    }
    let op = next_operation_id(&used)?;
    let mut pair = [cap.to_owned(), wall.to_owned()];
    pair.sort();
    let chain_id = format!("{}|{}|piece:0", pair[0], pair[1]);
    let mut changed = vec![];
    let mut terminals = 0;
    let mut singular_sets = vec![];
    for (id, s) in &all {
        let selected = ids.contains(id);
        let p = body.parent(id).map_err(no)?;
        let candidate = if let Some(j) = &joint {
            j.edit(source, s, &f, selected, &size)?
        } else {
            edit(p, s, &f, selected, &size, fillet)?
        };
        let Some(edited) = candidate else {
            continue;
        };
        if !selected {
            terminals += 1
        }
        super::parent_orientation::certify(
            &edited,
            Some((p, &s.wall, &s.cap, &f.z)),
            &mut singular_sets,
        )?;
        let p = body.parents.iter_mut().find(|p| p.id == *id).unwrap();
        *p = edited;
        changed.push(id.clone());
        if selected {
            if let Some(j) = &joint {
                super::curved_parent_edit::assign_wall_lineage_at(
                    &mut body,
                    &s.wall,
                    &s.cap,
                    Some(j.knot(s.cap.upper)?),
                    &op,
                    &chain_id,
                )?
            } else {
                assign_wall_lineage(&mut body, &s.wall, &s.cap, false, &op, &chain_id)?
            }
        }
    }
    if terminals != 2 {
        return Err(no("the straight rail needs two perpendicular end sectors"));
    }
    body.validate_interface_orientation().map_err(no)?;
    body.validate_structure().map_err(no)?;
    let overlap = joint
        .as_ref()
        .map(|j| j.overlap(&size))
        .unwrap_or_else(Q::zero);
    let report = report(
        &f,
        &size,
        fillet,
        chain_id,
        changed,
        singular_sets,
        &overlap,
    )?;
    Ok((body, report))
}

fn report(
    f: &Frame,
    size: &Q,
    fillet: bool,
    chain_id: String,
    changed: Vec<String>,
    singular_sets: Vec<SingularSetRecord>,
    overlap: &Q,
) -> R<ConstructionReport> {
    let volume = (&f.hi - &f.lo) * size * size;
    let interval = if fillet {
        let (lo, hi) = pi_interval();
        let four = Q::from_integer(4.into());
        (
            &volume * (Q::one() - hi / &four),
            &volume * (Q::one() - lo / four),
        )
    } else {
        let v = volume / Q::from_integer(2.into()) - overlap;
        (v.clone(), v)
    };
    let (delta, error) = report_interval(interval)?;
    let method="positive interior Jacobian, exact oriented interfaces, protected incident planes, supporting half-spaces and clearance from the normal-profile strip";
    Ok(ConstructionReport {
        chains: vec![ChainConstructionReport {
            chain_id,
            class: EdgeClass::C,
            curve_type: CurveType::Line,
            accuracy: ConstructionAccuracy::Exact,
            approximation_bound_mm: None,
            approximation_method: None,
            regularity: RegularityMode::Geometric,
            singular_sets,
            certificates: vec![CertificateRecord {
                name: "straight_exterior_parent_strip".into(),
                domain: "complete rail with perpendicular planar terminations".into(),
                method: method.into(),
                status: CertificateStatus::Valid,
                bound: None,
            }],
            affected_blocks: changed,
            knot_closure_size: 0,
            signed_volume_change_mm3: delta,
            signed_volume_error_bound_mm3: Some(error),
        }],
    })
}
