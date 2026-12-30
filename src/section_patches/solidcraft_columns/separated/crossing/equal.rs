//! Bind the certified orthogonal-bore operator to a native body. Its
//! incidence and exterior ownership are authoritative, including the
//! two branches that meet at each tangency.
use super::*;
use crate::{
    incidence::BlockSide,
    nurbs_body::{DesignBoundaryRegion, NurbsBody},
    nurbs_volume::NurbsVolume,
    orthogonal_sketch::{Bore, OrthogonalSketch, SweepPartition},
    sketch_layers::SketchLoop,
};

fn region(side: &BlockSide) -> BoundaryRegion {
    BoundaryRegion {
        parent_id: side.block.clone(),
        axis: side.axis,
        upper: side.upper,
        domain: [[Ratio::zero(), Ratio::one()]; 2],
    }
}

fn convert(p: SweepPartition, stock: &str, ids: &[String; 2]) -> Result<NurbsBody> {
    let parents = p
        .blocks
        .iter()
        .map(|b| NurbsVolume::from_bezier(b).map_err(|_| "invalid certified bore chart"))
        .collect::<Result<_>>()?;
    let interfaces = p
        .certificate
        .incidence
        .interfaces
        .iter()
        .map(|link| VolumeInterface {
            first: region(&link.first),
            second: region(&link.second),
            orientation: link.orientation,
        })
        .collect();
    let mut boundary_regions = vec![];
    for (side, label) in p.certificate.design_faces {
        let (op, role) = if let Some(name) = label
            .strip_prefix("bore/")
            .and_then(|s| s.strip_suffix("/wall"))
        {
            if !ids.iter().any(|id| id == name) {
                return Err("unknown crossing wall owner");
            }
            (name, "through_wall")
        } else if label == "start" || label == "end" || label == format!("outer/{stock}") {
            (stock, "stock")
        } else {
            return Err("unknown stock surface");
        };
        boundary_regions.push(DesignBoundaryRegion {
            region: region(&side),
            feature: format!("feature/{op}/{label}"),
            lineage: object([("operation_id", string(op)), ("role", string(role))]),
            metadata: object([]),
        });
    }
    Ok(NurbsBody {
        parents,
        interfaces,
        boundary_regions,
        embedded_edges: vec![],
    })
}

pub(super) fn exact(
    stock: &Bounds,
    center: [Q; 3],
    r: Q,
    block: &str,
    ids: [String; 2],
    axes: [usize; 2],
) -> Result<Spatial> {
    // Normalize by the radius so the lattice is unchanged by similarity.
    // Doubling the primitive grid leaves room for the original guard.
    let origin = stock.clone().map(|s| s[0].clone());
    let row = |x: [Q; 3]| {
        let [a, b, c] = [0, 1, 2].map(|i| (&x[i] - &origin[i]) / &r);
        [a, b, c, Q::one()]
    };
    let grid = encode_homogeneous_q(&[row(stock.clone().map(|s| s[1].clone())), row(center)])?;
    let doubled = |v: &[i64; 4]| -> Result<[i32; 4]> {
        let mut out = [0; 4];
        for (z, x) in out.iter_mut().zip(v) {
            *z = i32::try_from(*x)
                .ok()
                .and_then(|n| n.checked_mul(2))
                .ok_or("bore lattice exceeds integer range")?;
        }
        Ok(out)
    };
    let [l, w, h, radius] = doubled(&grid[0])?;
    let [x, y, z, _] = doubled(&grid[1])?;
    let size = i128::from(l) * i128::from(w) * i128::from(h);
    if size * 2 > i128::from(i64::MAX) {
        return Err("bore volume exceeds the exact partition range");
    }
    let sketch = OrthogonalSketch {
        outer: SketchLoop {
            id: block.into(),
            vertices: vec![[0, 0], [l, 0], [l, w], [0, w]],
        },
        height: h,
        fillets: vec![],
        bores: (0..2)
            .map(|i| Bore {
                id: ids[i].clone(),
                axis: axes[i],
                center: [x, y, z],
                radius,
            })
            .collect(),
    };
    let p = crate::steinmetz_partition::try_build(&sketch)?.ok_or("unsupported bore pair")?;
    let frame = Frame {
        axes: [0, 1, 2],
        signs: [1, 1, 1],
        center: origin,
        scale: Q::from_integer(radius.into()) / r,
    };
    lift(convert(p, block, &ids)?, &frame, SpatialMethod::EqualBores)
}
