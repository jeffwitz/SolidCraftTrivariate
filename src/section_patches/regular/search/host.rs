//! A convex host tiling proposes only its shared sides. The unpaired
//! perimeter is never used to define material, walls or design identities.
use super::*;
use crate::{
    constraint_system::Ratio,
    nurbs_volume::{rational, stored_ratio},
};

type Point = [Ratio; 2];

pub(super) fn cuts(
    original: &[Contour],
    rings: &[[Point; 4]],
) -> Result<ArrangementInput, &'static str> {
    let scale = Q::from_integer(sketch_corner_supports::SUPPORT_GRID.into());
    Ok(with_cuts(original, shared(rings, &scale)?))
}

/// The host is one chamber, not the whole stock. Work directly in the
/// primitive frame. Leave collinear T junctions to the final segment split:
/// they constrain the common trace, not where a spoke must land.
pub(super) fn chamber(
    boundary: &[P],
    hole: &[P],
    h2: f64,
    supports: &[Support],
) -> Option<Vec<cuts::Cut>> {
    let point = |p: &P| {
        Some([
            stored_ratio(p[0].clone()).ok()?,
            stored_ratio(p[1].clone()).ok()?,
        ])
    };
    let mut host = Vec::new();
    let n = boundary.len();
    for (i, p) in boundary.iter().enumerate() {
        let turn = planar::orient(&boundary[(i + n - 1) % n], p, &boundary[(i + 1) % n]);
        if turn < Q::zero() {
            return None;
        }
        if !turn.is_zero() {
            host.push(point(p)?);
        }
    }
    let inner = hole.iter().map(point).collect::<Option<Vec<_>>>()?;
    // A proposed spoke endpoint will become a control. Avoid consuming a
    // reserved rail before ranking the walks. Search::evaluate still checks
    // the complete closed and refined nets, including any induced junctions.
    let allowed = |[x, y]: Point| {
        let p = [rational(x), rational(y), Q::zero(), Q::one()];
        crate::exact::vector::encode_homogeneous_q(&[p]).is_ok_and(|controls| {
            sketch_corner_supports::capacity_controls(
                supports,
                sketch_corner_supports::SUPPORT_GRID,
                controls.iter(),
            )
        })
    };
    let quads = crate::sketch_optional_ring::chamber(&host, &inner, allowed, |q| {
        let (warning, peak) = bridges::merit(&q, h2)?;
        (!warning).then(|| f64::from_bits(peak))
    })?;
    shared(&quads, &Q::one()).ok()
}

fn shared(rings: &[[Point; 4]], scale: &Q) -> Result<Vec<cuts::Cut>, &'static str> {
    let mut vertices = BTreeMap::new();
    let mut sites = vec![];
    let mut edges = BTreeMap::new();
    let mut uses = Vec::<([usize; 2], bool, bool)>::new();
    for quad in rings {
        let ids = quad.map(|p| {
            *vertices.entry(p).or_insert_with(|| {
                sites.push(p.map(|v| rational(v) / scale));
                sites.len() - 1
            })
        });
        for (a, b) in ids.into_iter().zip(ids.into_iter().cycle().skip(1)) {
            let edge = [a.min(b), a.max(b)];
            if a == b {
                return Err("collapsed host edge");
            }
            if let Some(&i) = edges.get(&edge) {
                let (_, forward, shared) = &mut uses[i];
                if *shared || *forward == (a < b) {
                    return Err("invalid host incidence");
                }
                *shared = true;
            } else {
                edges.insert(edge, uses.len());
                uses.push((edge, a < b, false));
            }
        }
    }
    let mut lines = vec![];
    for (edge, _, shared) in uses {
        if shared {
            let [from, to] = edge.map(|i| sites[i].clone());
            lines.push(cuts::Cut { from, to });
        }
    }
    Ok(lines)
}
