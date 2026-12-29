//! Rebuild native incidence after a certified local preparation. No neighbor
//! is refined here; partial affine matches become explicit NURBS regions.

use super::{geometry::*, *};
use crate::exact::{bezier::Q, vector::dot3_q};
use crate::nurbs_interface::{Traces, DEFAULT_INTERFACE_CELL_BUDGET};
use num_traits::Zero;
use std::collections::{BTreeMap, BTreeSet};

fn area(region: &BoundaryRegion) -> Q {
    (q(region.domain[0][1]) - q(region.domain[0][0]))
        * (q(region.domain[1][1]) - q(region.domain[1][0]))
}

fn plane_key(face: &FacePiece) -> Option<[Q; 4]> {
    let frame = face.affine.as_ref()?;
    let normal = frame.normal();
    let weight = normal.iter().find(|v| !v.is_zero())?;
    Some([
        &normal[0] / weight,
        &normal[1] / weight,
        &normal[2] / weight,
        -dot3_q(&normal, &frame.origin) / weight,
    ])
}

fn opposed_link(link: VolumeInterface) -> Result<VolumeInterface, &'static str> {
    if !opposed(&link.first, &link.second, link.orientation) {
        return Err("coincident faces have equal outward orientation");
    }
    Ok(link)
}

/// Affine faces in a common plane have to overlap in every nonconstant
/// coordinate to share a patch. Extremes occur at corners. Equality on
/// a nonconstant projection is contact along at most a line.
fn separated(a: &FacePiece, b: &FacePiece) -> bool {
    fn range(face: &FacePiece, axis: usize) -> (&Q, &Q) {
        let start = &face.corners[0][axis];
        face.corners[1..]
            .iter()
            .fold((start, start), |(lo, hi), p| {
                (lo.min(&p[axis]), hi.max(&p[axis]))
            })
    }
    (0..3).any(|axis| {
        let (u, v) = range(a, axis);
        let (x, y) = range(b, axis);
        v < x || y < u || ((v == x || y == u) && (u != v || x != y))
    })
}

pub(crate) fn incidence(
    parents: &[NurbsVolume],
    faces: &[FacePiece],
) -> Result<Vec<VolumeInterface>, &'static str> {
    // One extraction per immutable parent, shared by every candidate.
    let traces = parents
        .iter()
        .map(|p| Traces::new(p).map(|view| (p.id.as_str(), view)))
        .collect::<Result<BTreeMap<_, _>, _>>()
        .map_err(|_| "invalid NURBS parent")?;
    let compare = |link: &VolumeInterface| {
        link.compare_traces(
            &traces[link.first.parent_id.as_str()],
            &traces[link.second.parent_id.as_str()],
            DEFAULT_INTERFACE_CELL_BUDGET,
        )
    };
    let mut keys = BTreeMap::<_, Vec<usize>>::new();
    for (i, face) in faces.iter().enumerate() {
        keys.entry(corner_key(face)).or_default().push(i);
    }
    let mut links = Vec::new();
    let mut full = BTreeSet::new();
    for group in keys.values() {
        for (i, &first) in group.iter().enumerate() {
            for &second in &group[i + 1..] {
                let (a, b) = (&faces[first], &faces[second]);
                if a.region.parent_id == b.region.parent_id {
                    continue;
                }
                let Some(orientation) = full_orientation(a, b) else {
                    continue;
                };
                let candidate = VolumeInterface {
                    first: a.region.clone(),
                    second: b.region.clone(),
                    orientation,
                };
                if compare(&candidate).is_err() {
                    continue;
                }
                links.push(opposed_link(candidate)?);
                full.extend([first, second]);
            }
        }
    }
    let mut planes = BTreeMap::<_, Vec<usize>>::new();
    for (i, face) in faces.iter().enumerate().filter(|(i, _)| !full.contains(i)) {
        if let Some(key) = plane_key(face) {
            planes.entry(key).or_default().push(i);
        }
    }
    for group in planes.values() {
        for (i, &first) in group.iter().enumerate() {
            for &second in &group[i + 1..] {
                let (a, b) = (&faces[first], &faces[second]);
                if a.region.parent_id == b.region.parent_id || separated(a, b) {
                    continue;
                }
                if let Some(candidate) = affine_overlap(a, b)? {
                    let candidate = opposed_link(candidate)?;
                    compare(&candidate).map_err(|_| "prepared parent interface trace mismatch")?;
                    links.push(candidate);
                }
            }
        }
    }
    Ok(links)
}

/// Caller supplies the construction-specific material-partition proof. This
/// function verifies exact incidence and semantic boundary coverage only.
pub(crate) fn assemble(
    source: &NurbsBody,
    parents: Vec<NurbsVolume>,
    embedded_edges: Vec<EmbeddedDesignEdge>,
) -> Result<NurbsBody, &'static str> {
    let faces = parents
        .iter()
        .map(pieces)
        .collect::<Result<Vec<_>, _>>()?
        .into_iter()
        .flatten()
        .collect::<Vec<_>>();
    let interfaces = incidence(&parents, &faces)?;
    let source_faces = super::lineage::source_pieces(source)?;
    let mut boundary_regions = Vec::new();
    for face in &faces {
        let covered: Q = interfaces
            .iter()
            .flat_map(|i| [&i.first, &i.second])
            .filter(|r| contains(&face.region, r))
            .map(area)
            .sum();
        if covered == area(&face.region) {
            continue;
        }
        if !covered.is_zero() {
            return Err("preparation leaves a mixed interior/exterior face region");
        }
        boundary_regions.push(super::lineage::inherit(
            face,
            &parents,
            source,
            &source_faces,
        )?);
    }
    let body = NurbsBody {
        parents,
        interfaces,
        boundary_regions,
        embedded_edges,
    };
    body.validate_structure()?;
    Ok(body)
}
