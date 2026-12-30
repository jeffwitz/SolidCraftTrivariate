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
    region: BoundaryRegion,
    p: &Profiles,
) -> Result<Vec<(BoundaryRegion, Option<Edge>, Option<usize>)>> {
    let mut bands = [[None; 2]; 2];
    for e in p.strips.get(&key(q)).into_iter().flatten() {
        let i = rim(q)
            .iter()
            .position(|k| k == e)
            .ok_or("lost contact edge")?;
        bands[1 - i % 2][usize::from(i == 1 || i == 2)] = Some(*e);
    }
    let parts = |[left, right]: [Option<Edge>; 2]| {
        let mut spans = vec![];
        let mut mid = [Ratio::zero(), Ratio::one()];
        if let Some(e) = left {
            mid[0] = Ratio::new(1, p.denominator.into())?;
            spans.push(([Ratio::zero(), mid[0]], Some(e)));
        }
        if let Some(e) = right {
            mid[1] = Ratio::new((p.denominator - 1).into(), p.denominator.into())?;
            spans.push(([mid[1], Ratio::one()], Some(e)));
        }
        spans.push((mid, None));
        Ok(spans)
    };
    let mut out = vec![];
    for (u, a) in parts(bands[0])? {
        for (v, b) in parts(bands[1])? {
            let mut tile = region.clone();
            tile.domain = [u, v];
            if let (Some(i), Some(j)) = (a, b) {
                if !p.charts.contains_key(&key(q)) {
                    return Err("missing corner chart");
                }
                let vertex = i
                    .into_iter()
                    .find(|k| j.contains(k))
                    .ok_or("missing corner identity")?;
                out.push((tile, None, Some(vertex)));
            } else {
                out.push((tile, a.or(b), None));
            }
        }
    }
    Ok(out)
}

pub(super) fn finish(
    s: &Stock,
    p: &Profiles,
    source: &WideNurbsBody,
    parents: Vec<WideNurbsVolume>,
    layers: usize,
    ancestry: &Map<Edge, Edge>,
) -> std::result::Result<FittedView, String> {
    let mut placed = collect(&s.view.cells, source, parents, layers, |q, region| {
        let Some(&j) = s.view.regions.get(&key(q)) else {
            return Ok(None);
        };
        let patches = regions(q, region, p)?
            .into_iter()
            .map(|(r, e, c)| (r, e.map(|k| ancestry[&k]), c))
            .collect();
        Ok(Some((j, patches)))
    })?;
    for ((_, rail), patch) in placed.origins.iter().zip(&mut placed.body.boundary_regions) {
        if let Some(limit) = rail.and_then(|e| p.bounds.get(&e)) {
            use crate::json::Json;
            patch.metadata = object([
                ("profile_bound_mm", Json::String(limit.to_string())),
                (
                    "profile_certificate",
                    Json::String("dual_plane_residual_full_strip".into()),
                ),
            ]);
        }
    }
    Ok(placed)
}

pub(super) type Patch = (BoundaryRegion, Option<Edge>, Option<usize>);

pub(super) fn collect(
    cells: &[Cell],
    source: &WideNurbsBody,
    parents: Vec<WideNurbsVolume>,
    layers: usize,
    exterior: impl Fn(Face, BoundaryRegion) -> Result<Option<(usize, Vec<Patch>)>>,
) -> std::result::Result<FittedView, String> {
    let mut boundary_regions = vec![];
    let mut interfaces = vec![];
    let mut origins = vec![];
    let mut pending = Map::new();
    let mut corners = Map::new();
    for (i, c) in cells.iter().enumerate() {
        for side in 0..6 {
            let q = patch(*c, side);
            let f = key(q);
            let region = BoundaryRegion {
                parent_id: parents[i].id.clone(),
                axis: side / 2,
                upper: side % 2 == 1,
                domain: [[Ratio::zero(), Ratio::one()]; 2],
            };
            if let Some((j, patches)) = exterior(q, region.clone())? {
                for (region, rail, corner) in patches {
                    let mut tag = source.boundary_regions[j].clone();
                    if let Some(v) = corner {
                        corners.insert(origins.len(), v);
                    }
                    if let Some(feature) = rail
                        .map(|[a, b]| format!("contact/{a}/{b}"))
                        .or_else(|| corner.map(|v| format!("corner/{v}")))
                    {
                        tag = DesignBoundaryRegion {
                            feature,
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
    let singular_vertices = crate::section_patches::certify_vertex_spans(&body)?;
    Ok(FittedView {
        body,
        origins,
        corners,
        singular_vertices,
        layers,
    })
}
