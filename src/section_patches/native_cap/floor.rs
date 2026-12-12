//! The re-entrant circular floor chamfer: the disk radius decreases towards
//! the floor and grows linearly back to the original radius up the wall.
//! Below the floor a common homothety of the fill and its adjoining traces
//! changes only the internal partition. Its scale is one on the far cap.
use super::contour::{q, side_controls, Extrusion};
use super::{regions, sizes, NativeCapEdit, NativeCapSelection, Split};
use crate::edge_ops::EdgeOperation;
use crate::exact::bezier::Q;
use crate::json::Json;
use crate::nurbs_body::NurbsBody;
use crate::nurbs_interface::BoundaryRegion;
use crate::nurbs_volume::{rational, NurbsVolume};
use crate::section_patches::geometry::exact_circle;
use crate::section_patches::jacobian3;
use crate::section_patches::through_cut::{localize_pocket_volume, worldize_pocket_volume};
use crate::section_patches::{BlindPocketRequest, CircularBlindPocket, PocketEntry};
use num_traits::{One, Signed, Zero};
use std::collections::{BTreeMap, BTreeSet};

type Result<T> = std::result::Result<T, &'static str>;

struct Profile<'a> {
    pocket: &'a CircularBlindPocket,
    radial: Q,
    axial: Q,
    far: Q,
    floor: Q,
    contact: Q,
}

impl Profile<'_> {
    // Radial inward displacement divided by the pocket radius.
    fn contraction(&self, z: &Q) -> Q {
        let upper = self.pocket.entry == PocketEntry::Upper;
        let inside_fill = if upper {
            z <= &self.floor
        } else {
            z >= &self.floor
        };
        let inside_cone = if upper {
            z < &self.contact
        } else {
            z > &self.contact
        };
        let t = if inside_fill {
            (z - &self.far) / (&self.floor - &self.far)
        } else if inside_cone {
            (z - &self.contact) / (&self.floor - &self.contact)
        } else {
            Q::zero()
        };
        t * &self.radial / &self.pocket.radius
    }
}

fn verify_wall(e: &Extrusion, wall: &BoundaryRegion, p: &Profile) -> Result<()> {
    let upper = p.pocket.entry == PocketEntry::Upper;
    let [a, b] = wall.domain[1].map(rational);
    let far = if upper { &a } else { &b };
    let other = if upper { &b } else { &a };
    if e.z_of(far) != p.floor || (e.z_of(other) - &p.floor).abs() <= p.axial {
        return Err("blind_floor_chamfer_wall_clearance");
    }
    let free = 1 - wall.axis;
    let bounds = &e.breaks[free];
    if wall.domain[0].map(rational) != [bounds[0].clone(), bounds.last().unwrap().clone()] {
        return Err("blind_floor_chamfer_partial_wall");
    }
    let degree = e.parent.degrees[free];
    for span in 0..bounds.len() - 1 {
        let idx = (span * degree..=(span + 1) * degree).collect::<Vec<_>>();
        let row = side_controls(e, wall.axis, wall.upper, &idx);
        if exact_circle(&row) != Some((p.pocket.centre.clone(), p.pocket.radius.clone())) {
            return Err("blind_floor_chamfer_wall_not_requested_circle");
        }
    }
    Ok(())
}

fn contract(e: &Extrusion, wall: Option<&BoundaryRegion>, p: &Profile) -> Result<NurbsVolume> {
    let [nu, nv, nw] = e.parent.shape;
    let mut controls: Vec<_> = e.parent.controls.iter().map(|h| h.map(q)).collect();
    let pw = e.parent.degrees[2];
    let radial_params = wall.map(|r| e.params(r.axis)).unwrap_or_default();
    for (s, ws) in e.w_breaks.windows(2).enumerate() {
        let ends = [
            p.contraction(&e.z_of(&ws[0])),
            p.contraction(&e.z_of(&ws[1])),
        ];
        if ends.iter().all(Q::is_zero) {
            continue;
        }
        if !e.plain_spans[s] {
            return Err("blind_floor_chamfer_support_not_extruded");
        }
        for i in 0..nu {
            for j in 0..nv {
                let mut side = [i, j];
                let influence = match wall {
                    Some(r) => {
                        let params = &radial_params;
                        let t = (&params[side[r.axis]] - &params[0])
                            / (params.last().unwrap() - &params[0]);
                        side[r.axis] = if r.upper {
                            e.parent.shape[r.axis] - 1
                        } else {
                            0
                        };
                        if r.upper {
                            t
                        } else {
                            Q::one() - t
                        }
                    }
                    None => Q::one(),
                };
                if influence.is_zero() {
                    continue;
                }
                let h = e.control(side[0], side[1], s * pw).map(q);
                for k in 0..=pw {
                    let t = Q::new(k.into(), pw.into());
                    let factor = &influence * (&ends[0] + t * (&ends[1] - &ends[0]));
                    let index = (i * nv + j) * nw + s * pw + k;
                    let original = e.parent.controls[index];
                    for d in 0..2 {
                        controls[index][d] =
                            q(original[d]) - &factor * (&h[d] - &p.pocket.centre[d] * &h[3]);
                    }
                }
            }
        }
    }
    e.parent
        .replace_controls_exact(&controls)
        .map_err(|_| "blind_floor_chamfer_coefficients_exceed_storage")
}

fn edit_ring(
    source: &NurbsVolume,
    wall: &BoundaryRegion,
    p: &Profile,
) -> Result<(NurbsVolume, Split, usize)> {
    let e = Extrusion::read(source)?;
    verify_wall(&e, wall, p)?;
    let contact = e.w_of(&p.contact);
    let at_floor = e.w_of(&p.floor);
    // Both slope breaks must be exact spline joints.
    if !e.w_breaks.contains(&at_floor) {
        return Err("blind_floor_chamfer_floor_joint_missing");
    }
    let e = super::spans::split_at(e, &contact)?;
    let volume = contract(&e, Some(wall), p)?;
    let cells = volume
        .extract_bezier()
        .map_err(|_| "blind_floor_chamfer_cell_extraction")?;
    let mut count = 0;
    for cell in cells {
        let h = cell.domain[2].map(rational).map(|w| e.z_of(&w));
        if h.iter().all(|z| p.contraction(z).is_zero()) {
            continue;
        }
        match jacobian3::verdict(cell.block.degrees, &cell.block.controls, &[]) {
            jacobian3::Verdict::Certified => (),
            jacobian3::Verdict::Negative(_) => return Err("blind_floor_chamfer_cell_folds"),
            jacobian3::Verdict::Inconclusive => {
                return Err("blind_floor_chamfer_cell_inconclusive")
            }
        }
        count += 1;
    }
    let mut range = [contact.clone(), at_floor];
    range.sort();
    Ok((
        volume,
        Split {
            w: Some(contact),
            range,
        },
        count,
    ))
}

pub(in crate::section_patches) fn chamfer_pocket_floor(
    body: &NurbsBody,
    req: &BlindPocketRequest,
    selection: &NativeCapSelection,
    operation: EdgeOperation,
) -> Result<NativeCapEdit> {
    if !matches!(operation, EdgeOperation::Chamfer { .. }) {
        return Err("blind_floor_fillet_unsupported");
    }
    let [radial, axial] = sizes(operation)?;
    let pocket = &req.pocket;
    if !radial.is_positive() || radial >= pocket.radius {
        return Err("blind_floor_chamfer_radial_clearance");
    }
    if !axial.is_positive() || axial >= pocket.depth {
        return Err("blind_floor_chamfer_wall_clearance");
    }
    let source_regions = body.boundary_regions.iter().filter(|r| {
        r.lineage.field("operation_id").and_then(Json::text) == Ok(&pocket.operation_id)
            && r.lineage.field("sketch_entity_id").and_then(Json::text) == Ok(&pocket.entity)
    });
    let floors: Vec<_> = source_regions
        .clone()
        .filter(|r| r.lineage.field("role").and_then(Json::text) == Ok("blind_floor"))
        .collect();
    let walls: Vec<_> = source_regions
        .filter(|r| {
            r.feature == selection.wall_feature
                && r.lineage.field("role").and_then(Json::text) == Ok("blind_wall")
        })
        .collect();
    let upper = pocket.entry == PocketEntry::Upper;
    if floors.len() != 1 || walls.len() != 4 || walls.iter().any(|w| w.region.axis >= 2) {
        return Err("blind_floor_chamfer_requires_compact_disk");
    }
    let center = &floors[0].region;
    if center.axis != 2 || center.upper != upper {
        return Err("blind_floor_chamfer_floor_orientation");
    }
    let lookup = |id: &str| {
        let v = body
            .parents
            .iter()
            .find(|p| p.id == id)
            .ok_or("blind_floor_chamfer_parent_missing")?;
        localize_pocket_volume(v, &req.frame)
    };
    let fill = Extrusion::read(&lookup(&center.parent_id)?)?;
    if fill.plain_spans.iter().any(|b| !b) {
        return Err("blind_floor_chamfer_floor_not_extruded");
    }
    let floor = fill.z[usize::from(upper)].clone();
    let contact = if upper {
        &floor + &axial
    } else {
        &floor - &axial
    };
    let profile = Profile {
        pocket,
        radial,
        axial,
        far: fill.z[usize::from(!upper)].clone(),
        floor,
        contact,
    };
    let mut changes = BTreeMap::new();
    let mut splits = BTreeMap::new();
    let mut count = 0;
    for wall in walls {
        let id = &wall.region.parent_id;
        let (volume, split, cells) = edit_ring(&lookup(id)?, &wall.region, &profile)?;
        if splits.insert(id.clone(), split).is_some() {
            return Err("blind_floor_chamfer_ambiguous_wall");
        }
        changes.insert(id.clone(), volume);
        count += cells;
    }
    // A positive slice homothety about the same centre preserves the disk
    // certificate, including exactly the original singular boundary rails.
    changes.insert(center.parent_id.clone(), contract(&fill, None, &profile)?);
    let mut out = body.clone();
    let mut changed = Vec::new();
    for v in &mut out.parents {
        if let Some(local) = changes.get(&v.id) {
            *v = worldize_pocket_volume(local, &req.frame)?;
            changed.push(v.id.clone());
        }
    }
    out.boundary_regions = regions(
        body,
        &selection.wall_feature,
        &splits,
        &BTreeSet::new(),
        false,
        &[],
        selection.upper,
        operation,
    )?;
    out.validate_structure()?;
    out.validate_interface_orientation()?;
    let protected_interfaces = body
        .interfaces
        .iter()
        .filter(|link| {
            changes.contains_key(&link.first.parent_id)
                != changes.contains_key(&link.second.parent_id)
        })
        .count();
    Ok(NativeCapEdit {
        body: out,
        changed,
        protected_interfaces,
        certified_cells: count,
    })
}
