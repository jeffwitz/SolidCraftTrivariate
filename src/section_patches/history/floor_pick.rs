//! Resolve a circular pocket floor from its two *current* presented faces.
use super::{PickResolver, Result};
use crate::edge_ops::EdgeOperation;
use crate::nurbs_body::NurbsBody;
use crate::section_patches::{BlindPocketRequest, PocketEntry};
use num_traits::ToPrimitive;
use std::collections::BTreeSet;

pub(super) struct FloorRim {
    floor: BTreeSet<usize>,
    wall: BTreeSet<usize>,
    pick: PocketFloorPick,
}

/// The floor contour and a physical circle for verifying the host edge.
/// The cap-edit polarity is opposite the opening, including lower-entry cuts.
#[derive(Clone, Debug)]
pub struct PocketFloorPick {
    pub contour: String,
    pub upper: bool,
    pub centre_mm: [f64; 3],
    pub normal: [f64; 3],
    pub radius_mm: f64,
}

impl PickResolver {
    pub(crate) fn register_pocket_floor(
        &mut self,
        body: &NurbsBody,
        request: &BlindPocketRequest,
        treatment: Option<EdgeOperation>,
    ) -> Result<()> {
        let pocket = &request.pocket;
        let floor_feature = format!("feature/{}/floor", pocket.contour);
        let wall_feature = format!("feature/{}/wall", pocket.contour);
        let mut floor = BTreeSet::new();
        let mut wall = BTreeSet::new();
        let mut bevel = BTreeSet::new();
        let upper = pocket.entry == PocketEntry::Lower;
        let floor_tag = if upper { "end" } else { "start" };
        for (face, &r) in self.face_regions.iter().enumerate() {
            let region = &body.boundary_regions[r];
            let lineage = &region.lineage;
            if lineage.field("operation_id").and_then(|v| v.text()) != Ok(&pocket.operation_id)
                || lineage.field("sketch_entity_id").and_then(|v| v.text()) != Ok(&pocket.entity)
            {
                continue;
            }
            match lineage.field("role").and_then(|v| v.text()) {
                Ok("blind_floor") if region.feature == floor_feature => {
                    floor.insert(face);
                }
                Ok("blind_wall") if region.feature == wall_feature => {
                    wall.insert(face);
                }
                Ok("cap_chamfer")
                    if region.feature == wall_feature
                        && region
                            .metadata
                            .field("contact_rails")
                            .and_then(|r| r.field("cap"))
                            .and_then(|c| c.text())
                            == Ok(floor_tag) =>
                {
                    bevel.insert(face);
                }
                _ => {}
            }
        }
        let Some(&face) = floor.first() else {
            return Ok(());
        };
        let region = &body.boundary_regions[self.face_regions[face]].region;
        let pick = floor_circle(body, request, region)?;
        match treatment {
            None if bevel.is_empty() => self.floor_rims.push(FloorRim { floor, wall, pick }),
            Some(EdgeOperation::Chamfer {
                setback_first_mm,
                setback_second_mm,
            }) if !bevel.is_empty() => {
                let mut floor_contact = pick.clone();
                floor_contact.radius_mm -=
                    setback_first_mm.numerator as f64 / setback_first_mm.denominator as f64;
                let mut wall_contact = pick;
                let step =
                    setback_second_mm.numerator as f64 / setback_second_mm.denominator as f64;
                for (coordinate, axis) in wall_contact.centre_mm.iter_mut().zip(wall_contact.normal)
                {
                    *coordinate += if upper { -step } else { step } * axis;
                }
                self.floor_rims.push(FloorRim {
                    floor,
                    wall: bevel.clone(),
                    pick: floor_contact,
                });
                self.floor_rims.push(FloorRim {
                    floor: bevel,
                    wall,
                    pick: wall_contact,
                });
            }
            _ => {}
        }
        Ok(())
    }

    /// The two incident faces must be the floor and wall of one recorded native
    /// pocket. Each exported arc of its single sketch circle has that identity.
    pub fn resolve_pocket_floor(&self, faces: [usize; 2]) -> Result<Option<&PocketFloorPick>> {
        let [a, b] = faces;
        let mut matches = self.floor_rims.iter().filter(|r| {
            (r.floor.contains(&a) && r.wall.contains(&b))
                || (r.floor.contains(&b) && r.wall.contains(&a))
        });
        let first = matches.next();
        if matches.next().is_some() {
            return Err("pocket_floor_pick_ambiguous");
        }
        Ok(first.map(|rim| &rim.pick))
    }
}

fn floor_circle(
    body: &NurbsBody,
    request: &BlindPocketRequest,
    region: &crate::nurbs_interface::BoundaryRegion,
) -> Result<PocketFloorPick> {
    let parent = body
        .parents
        .iter()
        .find(|p| p.id == region.parent_id)
        .ok_or("pocket_floor_pick_unknown_parent")?;
    let domain = parent
        .domain()
        .map_err(|_| "pocket_floor_pick_invalid_domain")?;
    let mut corner = domain.map(|v| v[0]);
    corner[region.axis] = domain[region.axis][usize::from(region.upper)];
    let point = parent
        .evaluate(corner)
        .map_err(|_| "pocket_floor_pick_invalid_plane")?
        .point;
    let frame = &request.frame;
    let axial = (0..3)
        .map(|k| (&point[k] - &frame.origin[k]) * &frame.normal[k])
        .sum::<crate::exact::bezier::Q>();
    let centre = std::array::from_fn::<_, 3, _>(|k| {
        &frame.origin[k]
            + &frame.x_axis[k] * &request.pocket.centre[0]
            + &frame.y_axis[k] * &request.pocket.centre[1]
            + &frame.normal[k] * &axial
    });
    let convert = |n: &crate::exact::bezier::Q| {
        n.to_f64()
            .filter(|value| value.is_finite())
            .ok_or("pocket_floor_pick_coordinate_capacity")
    };
    Ok(PocketFloorPick {
        contour: request.pocket.contour.clone(),
        upper: request.pocket.entry == PocketEntry::Lower,
        centre_mm: [
            convert(&centre[0])?,
            convert(&centre[1])?,
            convert(&centre[2])?,
        ],
        normal: [
            convert(&frame.normal[0])?,
            convert(&frame.normal[1])?,
            convert(&frame.normal[2])?,
        ],
        radius_mm: convert(&request.pocket.radius)?,
    })
}
