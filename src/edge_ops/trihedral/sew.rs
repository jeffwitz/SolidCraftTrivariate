use super::*;
use crate::{
    incidence::Orientation,
    json::{object, Json},
    nurbs_interface::{tangent_axes, BoundaryRegion, VolumeInterface},
};
use std::collections::BTreeMap;

pub(in crate::edge_ops) struct Side {
    pub(in crate::edge_ops) region: BoundaryRegion,
    pub(in crate::edge_ops) points: [Point; 4],
}

fn pair(a: &Side, b: &Side) -> Result<VolumeInterface> {
    for swap in [false, true] {
        for flip_first in [false, true] {
            for flip_second in [false, true] {
                if (0..4).all(|i| {
                    let u = (i >> 1) ^ usize::from(flip_first);
                    let v = (i & 1) ^ usize::from(flip_second);
                    a.points[i] == b.points[if swap { v * 2 + u } else { u * 2 + v }]
                }) {
                    return Ok(VolumeInterface {
                        first: a.region.clone(),
                        second: b.region.clone(),
                        orientation: Orientation {
                            swap,
                            flip_first,
                            flip_second,
                        },
                    });
                }
            }
        }
    }
    Err("incompatible trihedral interface")
}
fn exterior(s: &stock::Stock, face: Side, op: &str) -> Result<DesignBoundaryRegion> {
    for k in 0..3 {
        for high in [false, true] {
            if face.points.iter().all(|p| {
                if high {
                    p[k] == s.limit[k]
                } else {
                    p[k].is_zero()
                }
            }) {
                let f = s.faces[&(k, high)];
                return Ok(DesignBoundaryRegion {
                    region: face.region,
                    feature: f.feature.clone(),
                    lineage: f.lineage.clone(),
                    metadata: stock::metadata(f),
                });
            }
        }
    }
    let one = Q::one();
    let (label, owners) = if face
        .points
        .iter()
        .all(|p| p.iter().sum::<Q>() == &one + &one)
    {
        ("vertex".to_owned(), vec![0, 1, 2])
    } else {
        let k = (0..3)
            .find(|&k| {
                let [a, b] = tangent_axes(k);
                face.points
                    .iter()
                    .all(|p| p[k] >= one && &p[a] + &p[b] == one)
            })
            .ok_or("unmatched interior wall at chamfer junction")?;
        (format!("band{k}"), tangent_axes(k).to_vec())
    };
    let sources = owners
        .iter()
        .map(|&k| s.faces[&(k, false)].lineage.clone())
        .collect();
    Ok(DesignBoundaryRegion {
        region: face.region,
        feature: format!("{op}/{label}"),
        lineage: object([
            ("operation_id", Json::String(op.into())),
            ("role", Json::String(label)),
            ("sources", Json::Array(sources)),
        ]),
        metadata: object([]),
    })
}
pub(super) fn assemble(
    s: &stock::Stock,
    cells: &[Cell],
    parents: Vec<WideNurbsVolume>,
    op: &str,
) -> Result<WideNurbsBody> {
    sew(cells, parents, |side| exterior(s, side, op))
}

pub(in crate::edge_ops) fn sew(
    cells: &[Cell],
    parents: Vec<WideNurbsVolume>,
    classify: impl Fn(Side) -> Result<DesignBoundaryRegion>,
) -> Result<WideNurbsBody> {
    if cells.len() != parents.len() {
        return Err("reference cell count mismatch");
    }
    let mut groups = BTreeMap::<_, Vec<Side>>::new();
    for (p, c) in parents.iter().zip(cells) {
        for axis in 0..3 {
            for upper in [false, true] {
                let [a, b] = tangent_axes(axis);
                let points: [Point; 4] = from_fn(|i| {
                    let j = (usize::from(upper) << (2 - axis))
                        | ((i >> 1) << (2 - a))
                        | ((i & 1) << (2 - b));
                    c[j].clone()
                });
                let mut key = points.clone();
                key.sort();
                let region =
                    BoundaryRegion::whole(p, axis, upper).map_err(|_| "invalid corner parent")?;
                groups.entry(key).or_default().push(Side { region, points });
            }
        }
    }
    let mut interfaces = Vec::new();
    let mut boundary_regions = Vec::new();
    for mut sides in groups.into_values() {
        match sides.as_slice() {
            [a, b] => interfaces.push(pair(a, b)?),
            [_] => boundary_regions.push(classify(sides.pop().unwrap())?),
            _ => return Err("nonmanifold trihedral junction"),
        }
    }
    let out = WideNurbsBody {
        parents,
        interfaces,
        boundary_regions,
        embedded_edges: vec![],
    };
    out.validate_structure()?;
    out.validate_interface_orientation()?;
    Ok(out)
}
