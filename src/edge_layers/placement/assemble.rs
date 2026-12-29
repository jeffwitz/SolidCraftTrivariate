use super::profiles::Profiles;
use super::*;
use crate::{
    json::object,
    nurbs_body::DesignBoundaryRegion,
    nurbs_interface::{BoundaryRegion, VolumeInterface},
    nurbs_volume::WideNurbsVolume,
};

fn patch(c: Cell, s: usize) -> Face {
    let [a, b] = super::super::native::tangents(s / 2);
    let i = (s % 2) << (s / 2);
    [0, 1 << a, (1 << a) | (1 << b), 1 << b].map(|j| c[i | j])
}

/// Split only the boundary metadata at the exact contact parameters.
fn regions(
    q: Face,
    mut region: BoundaryRegion,
    p: &Profiles,
) -> Result<Vec<(BoundaryRegion, Option<Edge>)>> {
    let mut result = vec![];
    for e in p.strips.get(&key(q)).into_iter().flatten() {
        let i = rim(q)
            .iter()
            .position(|k| k == e)
            .ok_or("lost contact edge")?;
        let axis = 1 - i % 2;
        let upper = usize::from(i == 1 || i == 2);
        let cut = Ratio::new((1 + upper) as i128, 3)?;
        let mut strip = region.clone();
        strip.domain[axis][1 - upper] = cut;
        region.domain[axis][upper] = cut;
        result.push((strip, Some(*e)));
    }
    result.push((region, None));
    Ok(result)
}

pub(super) fn finish(
    s: &Stock,
    p: &Profiles,
    source: &WideNurbsBody,
    parents: Vec<WideNurbsVolume>,
    layers: usize,
    ancestry: &Map<Edge, Edge>,
) -> std::result::Result<FittedView, String> {
    let mut boundary_regions = vec![];
    let mut interfaces = vec![];
    let mut origins = vec![];
    let mut pending = Map::new();
    for (i, c) in s.view.cells.iter().enumerate() {
        for side in 0..6 {
            let q = patch(*c, side);
            let f = key(q);
            let region = BoundaryRegion {
                parent_id: parents[i].id.clone(),
                axis: side / 2,
                upper: side % 2 == 1,
                domain: [[Ratio::zero(), Ratio::one()]; 2],
            };
            if let Some(&j) = s.view.regions.get(&f) {
                for (region, rail) in regions(q, region, p)? {
                    let rail = rail.map(|k| ancestry[&k]);
                    let mut tag = source.boundary_regions[j].clone();
                    if let Some([a, b]) = rail {
                        tag = DesignBoundaryRegion {
                            feature: format!("contact/{a}/{b}"),
                            region: region.clone(),
                            lineage: object([]),
                            metadata: object([]),
                        };
                    }
                    tag.region = region;
                    boundary_regions.push(tag);
                    origins.push((j, rail));
                }
            } else if let Some((other, first)) = pending.remove(&f) {
                let orientation =
                    geometry::quad_orientation(&other, &q).ok_or("incompatible layer faces")?;
                interfaces.push(VolumeInterface {
                    first,
                    second: region,
                    orientation,
                });
            } else {
                pending.insert(f, (q, region));
            }
        }
    }
    if !pending.is_empty() {
        return Err("unmatched interior wall".into());
    }
    let body = WideNurbsBody {
        parents,
        boundary_regions,
        interfaces,
        embedded_edges: vec![],
    };
    body.validate_interface_orientation()?;
    body.validate_structure()?;
    crate::section_patches::certify_regular_spans(&body)?;
    Ok(FittedView {
        body,
        origins,
        layers,
    })
}
