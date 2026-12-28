//! An explicit dimensionless operation. A surface chart does not define
//! a distance in mm along a wall, or the envelope of a rolling ball.
use super::*;
use crate::{
    exact::{
        pullback::Source,
        tensor_jacobian::homogeneous_coordinate_derivative_numerator as derivative,
    },
    nurbs_volume::stored_ratio,
};

/// Use the selected parent's three inward parameter directions. Each
/// fraction locates an isoparametric trim on both relevant walls. Keep
/// their exact restrictions and the complete material behind the junction.
/// The bands and the corner piece follow the source map. They need not
/// be planar in world space. This never handles a physical chamfer request.
pub fn mapped_junction(
    body: &WideNurbsBody,
    parent: &str,
    upper: [bool; 3],
    fractions: [Ratio; 3],
    operation: &str,
) -> Result<WideNurbsBody> {
    identity(body, operation)?;
    let v = certified_parent(body, parent)?;
    let stock = stock::Stock::chart(body, v, upper, fractions.map(rational))?;
    let source = Source {
        degrees: v.degrees,
        knots: from_fn(|i| v.knots[i].iter().copied().map(rational).collect()),
        controls: v
            .controls
            .iter()
            .map(|p| p.map(|x| Q::from_integer(x.into())))
            .collect(),
    };
    construct(&stock, operation, |chart| {
        let map = from_fn(|i| {
            let c = chart.controls[i];
            from_fn(|j| Q::new(c[j].into(), c[3].into()))
        });
        let image = source.compose(&map)?;
        let mut knots = from_fn(|_| vec![]);
        for (out, k) in knots.iter_mut().zip(image.knots) {
            for t in k {
                out.push(stored_ratio(t).map_err(|_| "junction knot exceeds storage")?);
            }
        }
        WideNurbsVolume::from_exact(chart.id, image.degrees, knots, image.shape, &image.controls)
            .map_err(|_| "mapped junction exceeds native storage or degree limits")
    })
}

pub(in crate::edge_ops) fn certified_parent<'a>(
    body: &'a WideNurbsBody,
    parent: &str,
) -> Result<&'a WideNurbsVolume> {
    body.validate_structure()?;
    if body.parents.len() != 1 || !body.interfaces.is_empty() || !body.embedded_edges.is_empty() {
        return Err("operation requires an isolated untrimmed parent");
    }
    let v = body.parent(parent)?;
    injective(v)?;
    Ok(v)
}

// In the dual frame of the three origin chords, prove strict positive
// column dominance of the derivative on every closed span. These columns
// form convex cones, so the integral of the derivative along ANY segment
// remains nonsingular. This proves global injectivity, even across knots.
fn injective(v: &WideNurbsVolume) -> Result<()> {
    let edge: [Point; 3] = from_fn(|a| origin_chord(v, a));
    let dual: [Point; 3] = from_fn(|a| cross3_q(&edge[(a + 1) % 3], &edge[(a + 2) % 3]));
    if !dot3_q(&dual[0], &edge[0]).is_positive() {
        return Err("no positive chart reference frame");
    }
    for view in v.extract_bezier().map_err(|_| "source extraction failed")? {
        for j in 0..3 {
            let mut columns = vec![];
            for k in 0..3 {
                columns.push(derivative(v.degrees, &view.block.controls, k, j)?.1);
            }
            for i in 0..columns[0].len() {
                let column = from_fn(|k| columns[k][i].clone());
                let d: [Q; 3] = from_fn(|a| dot3_q(&dual[a], &column));
                if d[j] <= d[(j + 1) % 3].abs() + d[(j + 2) % 3].abs() {
                    return Err("could not certify global chart injectivity");
                }
            }
        }
    }
    Ok(())
}
