//! Orthogonal stock corner on two straight peripheral charts.
//! The circular rail shrinks to a pole at the treated cap. The constant
//! centre and cap meridian then describe an exact spherical octant.
use super::*;
use crate::{constraint_system::Ratio, exact::polynomial as poly};
use contour::{dot, q};
type H = [Q; 4];

struct Side {
    id: String,
    end: bool,
    normal: P,
    fraction: Q,
}

fn supports(
    body: &NurbsBody,
    sel: &NativeCapSelection,
    ids: &[String],
    r: &Q,
) -> Result<(P, Vec<Side>)> {
    if ids.len() != 2 || ids[0] >= ids[1] || !sel.wall_feature.starts_with("outer/") {
        return Err("stock_corner_identity");
    }
    let mut pieces = treated_pieces(body, &sel.wall_feature, sel.upper)?;
    contour::select_orthogonal_junction(&mut pieces, ids)?;
    let mut corners = BTreeMap::<P, Vec<_>>::new();
    for piece in &pieces {
        for p in [&piece.a, &piece.b] {
            corners.entry(p.clone()).or_default().push(piece);
        }
    }
    let mut matches = Vec::new();
    for (p, incident) in corners {
        let [a, b] = incident.as_slice() else {
            continue;
        };
        let normals = [a.normal_at(&p)?, b.normal_at(&p)?];
        if !dot(&normals[0], &normals[1]).is_zero() {
            continue;
        }
        let mut sides = vec![];
        for (i, piece) in incident.iter().enumerate() {
            let v = body.parent(&piece.parent)?;
            if piece.axis != 1
                || !piece.upper
                || piece.range != [Q::zero(), Q::one()]
                || v.shape != [2, 2, 2]
                || v.degrees != [1, 1, 1]
                || v.controls.iter().any(|c| c[3] != v.controls[0][3])
            {
                return Err("stock_corner_requires_plain_band");
            }
            let e = Extrusion::read(v)?;
            let end = e.point(1, 1) == p;
            if e.point(usize::from(end), 1) != p {
                return Err("stock_corner_end");
            }
            let length = dot(&sub(&e.point(usize::from(!end), 1), &p), &normals[1 - i]);
            if &length <= r {
                return Err("stock_corner_clearance");
            }
            sides.push(Side {
                id: piece.parent.clone(),
                end,
                normal: normals[i].clone(),
                fraction: r / length,
            });
        }
        matches.push((p, sides));
    }
    if matches.len() != 1 {
        return Err("stock_corner_requires_adjacent_walls");
    }
    Ok(matches.pop().unwrap())
}

// From a tangency point toward the junction, t = tan(angle/2).
// The two half arcs meet at (3/5,4/5) and (4/5,3/5). A positive
// linear gauge makes the endpoint weights one on both charts.
fn basis(round: bool, first: bool) -> Result<Vec<[Q; 3]>> {
    if !round {
        return Ok(vec![[q(1), q(0), q(1)], [q(1) / q(2), q(1) / q(2), q(1)]]);
    }
    let t = q(1) / q(if first { 2 } else { 3 });
    let t2 = &t * &t;
    let gauge = vec![q(1), (q(1) + &t2).recip() - q(1)];
    let rows = [
        vec![q(1), q(0), -&t2],
        vec![q(0), q(2) * t],
        vec![q(1), q(0), t2],
    ];
    let mut net = vec![[q(0), q(0), q(0)]; 4];
    for (j, p) in rows.iter().enumerate() {
        for (i, c) in poly::power_to_bernstein(&poly::mul(p, &gauge), 3)?
            .into_iter()
            .enumerate()
        {
            net[i][j] = c;
        }
    }
    Ok(net)
}

fn line(a: &H, b: &H, t: &Q) -> H {
    std::array::from_fn(|i| &a[i] + t * (&b[i] - &a[i]))
}

fn patch(
    v: &mut NurbsVolume,
    side: &Side,
    other: &Side,
    p: &P,
    r: &Q,
    arc: &[[Q; 3]],
) -> Result<()> {
    let [nu, nv, nw] = v.shape;
    let degree = arc.len() - 1;
    let mut net = Vec::new();
    let center: P = std::array::from_fn(|i| &p[i] + r * (&side.normal[i] + &other.normal[i]));
    for i in 0..=degree * 2 {
        let j = if side.end { degree * 2 - i } else { i };
        let s = q(j as i64) / q(degree as i64);
        for radial in 0..nv {
            for k in 0..nw {
                let get = |u: usize| v.controls[(u * nv + radial) * nw + k].map(q);
                let a = get(if side.end { nu - 1 } else { 0 });
                let b = get(if side.end { 0 } else { nu - 1 });
                let cut = if radial + 1 < nv {
                    line(&a, &b, &side.fraction)
                } else {
                    let delta: P = std::array::from_fn(|l| &center[l] * &a[3] - &a[l]);
                    let radius = dot(&delta, &side.normal);
                    if radius.is_negative() || dot(&delta, &other.normal) != radius {
                        return Err("stock_corner_incompatible_miter");
                    }
                    let [x, y, w] = &arc[degree - j.min(degree)];
                    let mut h = a.clone().map(|c| c * w);
                    for l in 0..2 {
                        h[l] = &center[l] * &h[3]
                            - &radius * (x * &side.normal[l] + y * &other.normal[l]);
                    }
                    h
                };
                net.push(if j > degree {
                    line(&cut, &b, &(&s - q(1)))
                } else if radial + 1 < nv {
                    line(&a, &cut, &s)
                } else {
                    cut
                });
            }
        }
    }
    let mid = if side.end {
        q(1) - &side.fraction
    } else {
        side.fraction.clone()
    };
    let knot = crate::nurbs_body::geometry::stored(&mid)?;
    v.shape = [degree * 2 + 1, nv, nw];
    v.degrees = [degree, v.degrees[1], v.degrees[2]];
    v.knots[0] = [
        vec![Ratio::zero(); degree + 1],
        vec![knot; degree],
        vec![Ratio::one(); degree + 1],
    ]
    .concat();
    v.controls =
        crate::curved_skeleton::integral_controls(&net).map_err(|_| "stock_corner_overflow")?;
    v.validate().map_err(|_| "stock_corner_invalid_net")?;
    Ok(())
}

pub(in crate::section_patches) fn apply(
    body: &NurbsBody,
    sel: &NativeCapSelection,
    ids: &[String],
    op: EdgeOperation,
    cap: bool,
) -> Result<NurbsBody> {
    let [r, b] = sizes(op)?;
    if r != b {
        return Err("stock_corner_equal_setbacks");
    }
    let (p, sides) = supports(body, sel, ids, &r)?;
    let mut out = if cap {
        edit_selected(body, sel, op, ids)?.body
    } else {
        body.clone()
    };
    let round = matches!(op, EdgeOperation::Fillet { .. });
    for (i, side) in sides.iter().enumerate() {
        let v = out
            .parents
            .iter_mut()
            .find(|v| v.id == side.id)
            .ok_or("stock_corner_parent")?;
        patch(v, side, &sides[1 - i], &p, &r, &basis(round, i == 0)?)?;
        for cell in v.extract_bezier().map_err(|_| "stock_corner_extraction")? {
            let rails = if cap
                && (round
                    || rational(cell.domain[0][usize::from(side.end)].clone())
                        == q(i64::from(side.end)))
                && rational(cell.domain[2][usize::from(sel.upper)].clone())
                    == q(i64::from(sel.upper))
            {
                vec![[None, Some(true), Some(sel.upper)]]
            } else {
                vec![]
            };
            if jacobian3::verdict(cell.block.degrees, &cell.block.controls, &rails)
                != jacobian3::Verdict::Certified
            {
                return Err("stock_corner_jacobian");
            }
        }
        let mut extra = vec![];
        for face in &mut out.boundary_regions {
            if face.region.parent_id != side.id || face.region.axis != 1 || !face.region.upper {
                continue;
            }
            let mut trimmed = face.clone();
            let knot = v.knots[0][v.degrees[0] + 1];
            trimmed.region.domain[0][usize::from(!side.end)] = knot.clone();
            face.region.domain[0][usize::from(side.end)] = knot;
            if let Json::Object(fields) = &mut trimmed.lineage {
                fields.insert(
                    "role".into(),
                    Json::String(
                        if round {
                            "stock_corner_fillet"
                        } else {
                            "stock_corner_chamfer"
                        }
                        .into(),
                    ),
                );
            }
            extra.push(trimmed);
        }
        out.boundary_regions.extend(extra);
    }
    out.validate_structure()?;
    out.validate_interface_orientation()?;
    Ok(out)
}
