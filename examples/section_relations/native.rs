//! One diagnostic trilinear parent per quad. No recipe mutation or merge.
use super::*;
use solidcraft_trivariate::{
    bracket::BracketBlock,
    complex_audit,
    constraint_system::Ratio,
    incidence::BlockSide,
    nurbs_body::{DesignBoundaryRegion, NurbsBody},
    nurbs_interface::{BoundaryRegion, VolumeInterface},
    nurbs_volume::NurbsVolume,
    spatial_certificate::CertificateStatus,
};
use std::collections::BTreeMap;

fn region(s: &BlockSide) -> BoundaryRegion {
    BoundaryRegion {
        parent_id: s.block.clone(),
        axis: s.axis,
        upper: s.upper,
        domain: [[Ratio::zero(), Ratio::one()]; 2],
    }
}

fn make_block(i: usize, q: &Quad, h: i64) -> BracketBlock {
    BracketBlock {
        id: format!("section-{i}"),
        degrees: [1; 3],
        controls: [0, 3, 1, 2]
            .into_iter()
            .flat_map(|k| [0, h].map(move |z| [q[k][0], q[k][1], z, GRID]))
            .collect(),
    }
}

// Match a complete ordered chain on each source side. Only stock walls
// may be split. Forbid a missing piece, duplicate owner or stray join.
fn walls(s: &Scene, cells: &[Quad]) -> Result<BTreeMap<(V, V), String>> {
    let mut boundary = BTreeMap::new();
    for (id, l) in s.ids.iter().zip(std::iter::once(&s.stock).chain(&s.cuts)) {
        for (k, (a, b)) in edges(l).enumerate() {
            let mut v = cells
                .iter()
                .flatten()
                .copied()
                .filter(|&p| turn(a, b, p) == 0 && dot(sub(p, a), sub(p, b)) <= 0)
                .collect::<Vec<_>>();
            v.sort_by_key(|&p| dot(sub(p, a), sub(b, a)));
            v.dedup();
            if v.first() != Some(&a) || v.last() != Some(&b) || (id != &s.ids[0] && v.len() != 2) {
                return Err("lost source wall");
            }
            for pair in v.windows(2) {
                let key = if id == &s.ids[0] {
                    (pair[0], pair[1])
                } else {
                    (pair[1], pair[0])
                };
                boundary.insert(key, format!("wall/{id}/{k}"));
            }
        }
    }
    Ok(boundary)
}

pub fn reopen(s: &Scene, cells: &[Quad]) -> Result<NurbsBody> {
    let mut boundary = walls(s, cells)?;
    let mut blocks = Vec::new();
    let mut faces = Vec::new();
    for (i, q) in cells.iter().enumerate() {
        quality(q, s.height).ok_or("uncertified prism")?;
        let block = make_block(i, q, s.height);
        let side = |axis, upper| BlockSide {
            block: block.id.clone(),
            axis,
            upper,
        };
        for (edge, (axis, upper)) in edges(q).zip([(1, false), (0, true), (1, true), (0, false)]) {
            if let Some(label) = boundary.remove(&edge) {
                faces.push((side(axis, upper), label));
            }
        }
        faces.extend([
            (side(2, false), "bottom".into()),
            (side(2, true), "top".into()),
        ]);
        blocks.push(block);
    }
    if !boundary.is_empty() {
        return Err("incomplete source coverage");
    }
    let audit = complex_audit::audit_complex(&blocks, &faces)?;
    if audit
        .blocks
        .iter()
        .any(|b| b.status != CertificateStatus::Valid)
    {
        return Err("kernel determinant not certified");
    }
    if audit.boundary_components != 1 || !audit.incidence.collapsed.is_empty() {
        return Err("invalid shell");
    }
    let body = NurbsBody {
        parents: blocks
            .iter()
            .map(NurbsVolume::from_bezier)
            .collect::<std::result::Result<_, _>>()
            .map_err(|_| "invalid parent")?,
        interfaces: audit
            .incidence
            .interfaces
            .iter()
            .map(|l| VolumeInterface {
                first: region(&l.first),
                second: region(&l.second),
                orientation: l.orientation,
            })
            .collect(),
        boundary_regions: faces
            .into_iter()
            .map(|(side, feature)| DesignBoundaryRegion {
                region: region(&side),
                feature,
                lineage: Json::Null,
                metadata: object([]),
            })
            .collect(),
        embedded_edges: vec![],
    };
    body.validate_structure()?;
    body.validate_interface_orientation()?;
    let saved = body.to_json().to_string();
    let reopened = NurbsBody::from_json(&parse(&saved)?)?;
    if reopened != body {
        return Err("changed on reopening");
    }
    Ok(reopened)
}
