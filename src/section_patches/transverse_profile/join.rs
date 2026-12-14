use super::*;
use crate::nurbs_body::geometry::{affine_overlap, contains, pieces, FacePiece};
use crate::nurbs_interface::VolumeInterface;

/// Recover the original design identity for every exterior portion of the
/// two stock boxes. Only attach a curve interval when its parameter can be
/// transported exactly into the new rectangular side coordinates.
pub(super) fn inherit(body: &mut NurbsBody, stock: &NurbsBody, bounds: &Bounds) -> Result<()> {
    let source = &stock.parents[0];
    let originals = pieces(source)?;
    let mut labels = Vec::new();
    for r in &body.boundary_regions {
        let p = body.parent(&r.region.parent_id)?;
        let mut source_region = None;
        for (k, interval) in bounds.iter().enumerate() {
            for bound in interval {
                if on_plane(p, r, k, bound) {
                    source_region = stock
                        .boundary_regions
                        .iter()
                        .find(|old| on_plane(source, old, k, bound));
                }
            }
        }
        let Some(old) = source_region else {
            labels.push(None);
            continue;
        };
        let old_piece = originals
            .iter()
            .find(|piece| piece.region == old.region)
            .ok_or("transverse_profile_missing_source_face")?;
        let parts = pieces(p)?;
        let matched = parts
            .iter()
            .filter(|piece| contains(&r.region, &piece.region))
            .collect::<Vec<_>>();
        let mut meta = old.metadata.clone();
        if let Json::Object(fields) = &mut meta {
            fields.remove("source_domain");
            fields.remove("source_parameter_axis");
        }
        if let [piece] = matched.as_slice() {
            if let Some(link) = affine_overlap(piece, old_piece)? {
                if link.first == r.region && link.compare(p, source).is_ok() {
                    meta = crate::nurbs_body::transport_face_metadata(
                        stock,
                        old,
                        &link.second,
                        &link.first,
                        link.orientation,
                    )?;
                }
            }
        }
        labels.push(Some((old.feature.clone(), old.lineage.clone(), meta)));
    }
    for (r, fields) in body.boundary_regions.iter_mut().zip(labels) {
        if let Some((feature, lineage, metadata)) = fields {
            r.feature = feature;
            r.lineage = lineage;
            r.metadata = metadata;
        }
    }
    Ok(())
}

fn separator(body: &NurbsBody, k: usize, height: &Q) -> Result<Vec<FacePiece>> {
    let mut faces = Vec::new();
    for r in &body.boundary_regions {
        let p = body.parent(&r.region.parent_id)?;
        if on_plane(p, r, k, height) {
            faces.extend(
                pieces(p)?
                    .into_iter()
                    .filter(|s| contains(&r.region, &s.region)),
            );
        }
    }
    if faces.is_empty() {
        return Err("transverse_profile_separator_not_covered");
    }
    Ok(faces)
}

pub(super) fn assemble_slabs(
    a: &mut NurbsBody,
    b: &mut NurbsBody,
    stock: &NurbsBody,
    k: usize,
    h: &Q,
    bounds: &Bounds,
) -> Result<()> {
    let left = separator(a, k, h)?;
    let right = separator(b, k, h)?;
    let mut links = Vec::new();
    for l in &left {
        for r in &right {
            let Some(link) = affine_overlap(l, r)? else {
                continue;
            };
            validate_link(a, b, &link)?;
            links.push(link);
        }
    }
    if links.is_empty() {
        return Err("transverse_profile_separator_nonaffine");
    }
    a.boundary_regions
        .retain(|r| !left.iter().any(|f| contains(&r.region, &f.region)));
    b.boundary_regions
        .retain(|r| !right.iter().any(|f| contains(&r.region, &f.region)));
    inherit(a, stock, bounds)?;
    inherit(b, stock, bounds)?;
    b.parents.append(&mut a.parents);
    b.interfaces.append(&mut a.interfaces);
    b.interfaces.extend(links);
    b.boundary_regions.append(&mut a.boundary_regions);
    b.validate_structure()
        .map_err(|_| "transverse_profile_incomplete_interface_coverage")?;
    b.validate_interface_orientation()
        .map_err(|_| "transverse_profile_invalid_interface_orientation")?;
    Ok(())
}
fn validate_link(a: &NurbsBody, b: &NurbsBody, l: &VolumeInterface) -> Result<()> {
    l.compare(
        a.parent(&l.first.parent_id)?,
        b.parent(&l.second.parent_id)?,
    )
    .map_err(|_| "transverse_profile_separator_trace_mismatch")?;
    Ok(())
}

pub(super) fn stack(
    base: &mut NurbsBody,
    band: &mut NurbsBody,
    rear: &NurbsBody,
    h: &Q,
) -> Result<()> {
    let mut links = vec![];
    let left = separator(base, 2, h)?;
    let right = separator(band, 2, h)?;
    super::perforated::prefix(band, "cap/");
    for l in &left {
        let curved = rear.parent(&l.region.parent_id).is_ok();
        for r in &right {
            let mut link = if curved {
                if l.region.parent_id != r.region.parent_id || l.region.domain != r.region.domain {
                    continue;
                }
                VolumeInterface {
                    first: l.region.clone(),
                    second: r.region.clone(),
                    orientation: crate::incidence::Orientation {
                        swap: false,
                        flip_first: false,
                        flip_second: false,
                    },
                }
            } else {
                if rear.parent(&r.region.parent_id).is_ok() {
                    continue;
                }
                let Some(i) = affine_overlap(l, r)? else {
                    continue;
                };
                i
            };
            link.second.parent_id.insert_str(0, "cap/");
            validate_link(base, band, &link)?;
            links.push(link);
        }
    }
    let remove = |b: &mut NurbsBody| -> Result<()> {
        let mut regions = vec![];
        for r in &b.boundary_regions {
            if !on_plane(b.parent(&r.region.parent_id)?, r, 2, h) {
                regions.push(r.clone());
            }
        }
        b.boundary_regions = regions;
        Ok(())
    };
    remove(base)?;
    remove(band)?;
    base.parents.append(&mut band.parents);
    base.interfaces.append(&mut band.interfaces);
    base.interfaces.extend(links);
    base.boundary_regions.append(&mut band.boundary_regions);
    base.validate_structure()?;
    base.validate_interface_orientation()
}
