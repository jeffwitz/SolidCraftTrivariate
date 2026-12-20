//! Replace the uppermost wall spans only. Read the support from the native
//! body. No projection onto neighbours, face fitting or closure propagation.
use super::*;
use crate::{
    edge_ops::EdgeOperation,
    nurbs_body::{assembly, geometry::pieces},
    nurbs_volume::rational,
    section_patches::CapTreatment,
};
use std::collections::BTreeSet;

// The original C0 station becomes the prefix endpoint. Do not normalize its
// domain: every old parameter below the join must still mean the same thing.
fn shorten(p: &mut NurbsVolume) -> Result<Ratio> {
    let n = p.shape[2];
    if n < 5 || p.degrees[2] != 2 {
        return Err("no terminal sweep span");
    }
    let z = p.knots[2][n - 1];
    if p.knots[2][n - 2] != z {
        return Err("noninterpolating station");
    }
    p.shape[2] -= 2;
    p.knots[2].truncate(n);
    p.knots[2].push(z);
    p.controls = p
        .controls
        .chunks_exact(n)
        .flat_map(|row| row[..n - 2].iter().copied())
        .collect();
    p.validate().map_err(|_| "invalid rim prefix")?;
    Ok(z)
}

// Each of the two faces carries just one physical contact. The other
// longitudinal edge is a construction join, never a new design edge.
fn contact(face: &mut DesignBoundaryRegion, wall: bool) -> Result<()> {
    let Json::Object(fields) = &mut face.metadata else {
        return Err("missing rim metadata");
    };
    fields.insert(
        "contact_rails".into(),
        object([
            ("cap", text("end")),
            ("wall", text("below")),
            ("on_this_face", text(if wall { "wall" } else { "cap" })),
        ]),
    );
    Ok(())
}

fn boundaries(
    body: &mut NurbsBody,
    i: usize,
    lobes: &[NurbsVolume],
    z: Ratio,
    cap: &CapTreatment,
) -> Result<()> {
    let p = &body.parents[i];
    let mut lip = Vec::new();
    let wall = format!("feature/{}/wall", cap.contour);
    let role = match cap.operation {
        EdgeOperation::Fillet { .. } => "cap_fillet",
        _ => "cap_chamfer",
    };
    for face in &mut body.boundary_regions {
        if face.region.parent_id != p.id {
            continue;
        }
        match (face.region.axis, face.region.upper) {
            (2, false) => (),
            (2, true) => face.region = region(&lobes[1], 2, true)?,
            (0, false) if face.feature == wall => {
                let mut side = face.clone();
                side.region = region(&lobes[0], 0, false)?;
                lip.push(side.clone());
                let feature = format!("feature/{}/upper_rim", cap.contour);
                side.feature = feature.clone();
                let entity = face.lineage.field("sketch_entity_id")?.text()?;
                side.lineage = lineage(&feature, role, Some(entity));
                if let Json::Object(fields) = &mut side.metadata {
                    fields.insert("source_wall".into(), text(&wall));
                    fields.insert(
                        "source_operation".into(),
                        face.lineage.field("operation_id")?.clone(),
                    );
                }
                for (j, axis, high, wall) in if lobes.len() == 2 {
                    [(0, 2, true, true), (1, 0, false, false)]
                } else {
                    [(3, 0, false, true), (4, 0, false, false)]
                } {
                    side.region = region(&lobes[j], axis, high)?;
                    contact(&mut side, wall)?;
                    lip.push(side.clone());
                }
                face.region.domain[1][1] = z;
            }
            _ => return Err("unexpected opening boundary"),
        }
    }
    if lip.len() != 3 {
        return Err("unknown upper opening");
    }
    body.boundary_regions
        .retain(|f| f.region.domain.iter().all(|[a, b]| a != b));
    body.boundary_regions.extend(lip);
    Ok(())
}

// Reuse existing links in their original clocks. A link on the back of a
// terminal cell becomes two regions on the untouched outer parent, split
// at an ALREADY existing knot. The floor is never in the replaced span.
fn trim(links: &mut [VolumeInterface], selected: &BTreeSet<String>, z: Ratio) -> Result<()> {
    for link in links {
        let ends = [&link.first, &link.second];
        if !ends.iter().any(|a| selected.contains(&a.parent_id)) {
            continue;
        }
        if link.orientation.swap || link.orientation.flip_second || ends.iter().any(|a| a.axis == 2)
        {
            return Err("invalid collar clock");
        }
        if ends
            .iter()
            .any(|a| selected.contains(&a.parent_id) && rational(a.domain[1][1]) <= rational(z))
        {
            continue;
        }
        for a in [&mut link.first, &mut link.second] {
            if a.domain[1] != [Ratio::zero(), Ratio::one()] {
                return Err("partial terminal neighbour");
            }
            a.domain[1][1] = z;
        }
    }
    Ok(())
}

impl Compiled {
    pub(in crate::section_patches) fn with_rim(&self, cap: &CapTreatment) -> Result<Self> {
        if self.cap.is_some() || !cap.upper || self.opening.is_none() {
            return Err("need an untreated upper opening");
        }
        // The entire cycle must use a single meridian, never per-sector
        // guides (which would break the two neighbouring angular traces).
        for guide in 0..3 {
            match self.insert(cap, guide) {
                Err(
                    "rim closed-cell regularity not proved" | "rim lattice outside native storage",
                ) if guide < 2 => continue,
                result => return result,
            }
        }
        unreachable!()
    }

    fn insert(&self, cap: &CapTreatment, guide: usize) -> Result<Self> {
        let mut body = (*self.body).clone();
        let mut certificates = self.certificates.clone();
        let mut selected = BTreeSet::new();
        let mut circle = None;
        let mut station = None;
        let mut contacts = Vec::new();
        for (i, c) in self.certificates.iter().enumerate() {
            if !matches!(c.wall, Some((0, _, _))) {
                continue;
            }
            let p = &mut body.parents[i];
            selected.insert(p.id.clone());
            let mut original = extract(p, c)?.elements;
            let top = original.pop().ok_or("empty opening parent")?;
            let group = collar::build(p, &top, cap.operation, &mut circle, guide)?;
            let z = shorten(p)?;
            if *station.get_or_insert(z) != z {
                return Err("inconsistent opening station");
            }
            certificates[i].bounds.pop();
            if extract(p, &certificates[i])?.elements != original {
                return Err("changed protected spans");
            }
            // Pair just the new faces, the two full protected traces and
            // their mates. Do not reassemble the incidence of remote cells.
            contacts.extend(
                pieces(p)?
                    .into_iter()
                    .filter(|s| s.region.axis == 2 && s.region.upper),
            );
            let mut lobes = vec![];
            for (cell, proof) in group {
                contacts.extend(pieces(&cell)?);
                lobes.push(cell);
                certificates.push(Certificate {
                    bounds: vec![proof],
                    wall: None,
                });
            }
            boundaries(&mut body, i, &lobes, z, cap)?;
            body.parents.extend(lobes);
        }
        let z = station.ok_or("no circular rim")?;
        for link in &body.interfaces {
            for (a, b) in [(&link.first, &link.second), (&link.second, &link.first)] {
                if selected.contains(&a.parent_id) && a.axis == 0 && a.upper {
                    let back = body
                        .parents
                        .iter()
                        .find(|p| p.id == b.parent_id)
                        .ok_or("missing back")?;
                    contacts.extend(pieces(back)?.into_iter().filter(|s| {
                        s.region.axis == b.axis
                            && s.region.upper == b.upper
                            && s.region.domain[1][0] == z
                    }));
                }
            }
        }
        trim(&mut body.interfaces, &selected, z)?;
        body.interfaces
            .extend(assembly::incidence(&body.parents, &contacts)?);
        body.validate_structure()?;
        body.validate_interface_orientation()?;
        Ok(Self {
            body: Arc::new(body),
            certificates,
            local: self.local,
            cap: Some(cap.clone()),
            stock: self.stock.clone(),
            opening: self.opening.clone(),
            layers: self.layers,
            floor_layer: self.floor_layer,
        })
    }
}
