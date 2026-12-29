//! A circular drill intersecting opposite planes cuts two translated
//! ellipses. Give the swept wall and the surrounding rectangular frame
//! the same angular weight function, as for the side-exit atlas.
use super::*;
use crate::{
    exact::{bezier::split, polynomial::sqrt_enclosure, sweep::paired},
    nurbs_body::DesignBoundaryRegion,
    nurbs_volume::WideNurbsVolume,
    section_patches::certify_vertex_spans,
    tolerance::{APPROX, COLUMN_RELATIVE},
};

mod skew;
struct Sleeve {
    center: [Point; 2],
    map: [Point; 2],
    bound: Q,
}

fn vector(f: &Json) -> Result<[Q; 3]> {
    let [a, b, c] = f.field("axis")?.items()? else {
        return Err("expected cylinder direction");
    };
    Ok([raw_literal(a)?, raw_literal(b)?, raw_literal(c)?])
}
pub(in crate::section_patches::solidcraft_columns) fn tilted(c: &Json) -> Result<bool> {
    let f = c.field("params")?.field("feature")?;
    Ok(f.field("type")?.text()? == "cylinder"
        && vector(f)?.iter().filter(|x| !x.is_zero()).count() > 1)
}

use super::crossing::owner;

// For slope v the section is r(I+v v^T/(1+sqrt(1+v.v))) of a unit circle.
// The operator norm of v v^T is v.v. Enclose the factor before rounding
// entries and centres, and bound the whole cylinder by affine interpolation.
fn ellipse(v: &Point, radius: &Q, mut center: [Point; 2]) -> Result<Sleeve> {
    let norm2 = v[0].pow(2) + v[1].pow(2);
    let rel = Q::new(
        COLUMN_RELATIVE.numerator.into(),
        COLUMN_RELATIVE.denominator.into(),
    );
    let limit = (radius * rel).min(Q::new(APPROX.numerator.into(), APPROX.denominator.into()));
    let (a, b) = sqrt_enclosure(&(Q::one() + &norm2), 64)?;
    let min = radius / (Q::one() + b);
    let max = radius / (Q::one() + a);
    let mut bound = (&max - &min) * norm2;
    let mut map = std::array::from_fn(|i| {
        std::array::from_fn(|j| {
            &min * &v[i] * &v[j] + if i == j { radius.clone() } else { Q::zero() }
        })
    });
    // Compact the rational representation on a guarded dyadic grid.
    // Keep entries that already have a small exact representation.
    let mut den = Q::one();
    while &den * &limit < Q::from_integer(16.into()) {
        den *= Q::from_integer(2.into())
    }
    for x in center.iter_mut().chain(&mut map).flatten() {
        if x.denom() > den.numer() {
            let q = (&*x * &den).round() / &den;
            bound += (&*x - &q).abs();
            *x = q;
        }
    }
    if bound > limit {
        return Err("oblique profile outside relative budget");
    }
    Ok(Sleeve { center, map, bound })
}

fn project(stock: &Bounds, feature: &Json, z: usize) -> Result<Sleeve> {
    let base = xyz(feature.field("base")?)?;
    let dir = vector(feature)?;
    let radius = raw_literal(feature.field("radius")?)?;
    let height = raw_literal(feature.field("height")?)?;
    if dir[z].is_zero() || !radius.is_positive() || !height.is_positive() {
        return Err("invalid drill direction or extent");
    }
    let xy = [(z + 1) % 3, (z + 2) % 3];
    let slope = xy.map(|i| &dir[i] / &dir[z]);
    let v2 = slope[0].pow(2) + slope[1].pow(2);
    let (min_stretch, stretch) = sqrt_enclosure(&(Q::one() + &v2), 64)?;
    let extra = &radius * sqrt_enclosure(&v2, 64)?.1;
    let dz = stock[z].each_ref().map(|p| p - &base[z]);
    let sign = dir[z].signum();
    let mut rail = dz.each_ref().map(|p| p * &sign);
    rail.sort();
    if &rail[0] * min_stretch < extra || &rail[1] * stretch + &extra > height {
        return Err("both tool caps must clear the stock");
    }
    let centers = dz.map(|u| std::array::from_fn(|j| &base[xy[j]] + &u * &slope[j]));
    let e = ellipse(&slope, &radius, centers)?;
    for p in &e.center {
        for j in 0..2 {
            let spread = &radius * sqrt_enclosure(&(Q::one() + slope[j].pow(2)), 64)?.1
                + &e.bound
                + &e.bound;
            if &p[j] - &spread <= stock[xy[j]][0] || &p[j] + spread >= stock[xy[j]][1] {
                return Err("oblique opening breaks out along a side");
            }
        }
    }
    Ok(e)
}

fn region(id: &str, axis: usize, upper: bool) -> BoundaryRegion {
    BoundaryRegion {
        parent_id: id.into(),
        axis,
        upper,
        domain: [[Ratio::zero(), Ratio::one()]; 2],
    }
}
fn tube(
    stock: &Bounds,
    axis: usize,
    e: &Sleeve,
    stock_id: &str,
    hole: &str,
) -> Result<WideNurbsBody> {
    let xy = [(axis + 1) % 3, (axis + 2) % 3];
    let rect = xy.map(|i| stock[i].clone());
    let mut body = WideNurbsBody {
        parents: vec![],
        interfaces: vec![],
        boundary_regions: vec![],
        embedded_edges: vec![],
    };
    let unit = circle([Q::zero(), Q::zero()], Q::one(), hole)?;
    let section = object([("id", string(hole)), ("nurbs_entities", unit)]);
    let mut profile = crate::curved_skeleton::profile_loop(&section)?;
    // Gauge normalization is allowed to rotate a loop. Bind the first
    // spoke to the support of the positive first section coordinate.
    let seam = profile
        .spans
        .iter()
        .position(|a| {
            let p = &a.controls[0];
            p[0] == p[2] && p[1].is_zero()
        })
        .ok_or("missing circular spoke")?;
    profile.spans.rotate_left(seam);
    let mid = |i: usize| (&rect[i][0] + &rect[i][1]) / Q::from_integer(2.into());
    let ring = [
        [2, 1],
        [2, 2],
        [1, 2],
        [0, 2],
        [0, 1],
        [0, 0],
        [1, 0],
        [2, 0],
    ]
    .map(|corner| {
        [0, 1].map(|j| {
            if corner[j] == 1 {
                mid(j)
            } else {
                rect[j][corner[j] / 2].clone()
            }
        })
    });
    let count = ring.len();
    let name = |i| format!("sleeve/{i}");
    for arc in profile.spans {
        let (a, b) = split(&arc.controls, &Q::new(1.into(), 2.into()));
        for half in [a, b] {
            let i = body.parents.len();
            let next = (i + 1) % count;
            let [inner, outer] = paired(&half, &ring[i], &ring[next])?;
            let parent = patch(name(i), axis, e, &stock[axis], &inner, &outer)?;
            body.parents.push(parent);
            body.interfaces.push(VolumeInterface {
                first: region(&name(i), 1, true),
                second: region(&name(next), 1, false),
                orientation: Orientation {
                    swap: false,
                    flip_first: false,
                    flip_second: false,
                },
            });
            for (dim, high) in [(0, false), (0, true), (2, false), (2, true)] {
                let (op, role) = if dim == 0 && !high {
                    (hole, "through_wall")
                } else {
                    (stock_id, "stock")
                };
                body.boundary_regions.push(DesignBoundaryRegion {
                    region: region(&name(i), dim, high),
                    feature: format!("feature/{op}/{role}"),
                    lineage: object([("operation_id", string(op)), ("role", string(role))]),
                    metadata: object([]),
                });
            }
        }
    }
    if body.parents.len() != count {
        return Err("missing ellipse sectors");
    }
    body.validate_structure()?;
    body.validate_interface_orientation()?;
    if !certify_vertex_spans(&body)?.is_empty() {
        return Err("singular oblique sleeve");
    }
    Ok(body)
}

fn patch(
    id: String,
    axis: usize,
    e: &Sleeve,
    z: &[Q; 2],
    inner: &[[Q; 3]],
    outer: &[[Q; 3]],
) -> Result<WideNurbsVolume> {
    let degree = [1, inner.len() - 1, 1];
    let mut controls = vec![];
    for (ring, arc) in [inner, outer].iter().enumerate() {
        for [u, v, w] in arc.iter() {
            for (i, d) in z.iter().enumerate() {
                let [x, y] = if ring == 0 {
                    [0, 1].map(|j| &e.center[i][j] * w + u * &e.map[j][0] + v * &e.map[j][1])
                } else {
                    [u.clone(), v.clone()]
                };
                let mut h = [x, y, d * w, w.clone()];
                h[..3].rotate_right((axis + 1) % 3);
                controls.push(h);
            }
        }
    }
    let knots = degree.map(|n| [vec![Ratio::zero(); n + 1], vec![Ratio::one(); n + 1]].concat());
    WideNurbsVolume::from_exact(id, degree, knots, degree.map(|n| n + 1), &controls)
        .map_err(|_| "oblique sweep outside wide storage")
}

fn operand(stock: &Bounds, block: &Json, tool: &Json) -> Result<(usize, Sleeve)> {
    let f = tool.field("params")?.field("feature")?;
    if f.field("operation")?.text()? != "cut" || tool.field("command")?.text()? != "timeline.add" {
        return Err("expected an oblique material removal");
    }
    let mut local = tool.clone();
    *child(child(child(&mut local, "params")?, "feature")?, "axis")? =
        Json::Array(vec![num(0), num(0), num(1)]);
    ordered(&object([(
        "commands",
        Json::Array(vec![(*block).clone(), local]),
    )]))
    .map_err(|_| "invalid oblique operand")?;
    let mut err = "need two unobstructed opposite openings";
    let dir = vector(f)?;
    let mut priority = Q::zero();
    for k in 0..3 {
        if dir[k].is_zero() {
            continue;
        }
        match project(stock, f, k) {
            Ok(ellipse) => return Ok((k, ellipse)),
            Err(e) => {
                if dir[k].abs() > priority {
                    err = e;
                    priority = dir[k].abs()
                }
            }
        }
    }
    Err(err)
}

pub(super) fn build(stock: &Bounds, commands: &[&Json]) -> Result<Spatial> {
    match commands {
        [block, tool] => {
            let (k, e) = operand(stock, block, tool)?;
            let body = tube(stock, k, &e, &owner(block)?, &owner(tool)?)?;
            Ok(Spatial {
                body,
                method: SpatialMethod::Oblique { bound: e.bound },
            })
        }
        [block, a, b]
            if [a, b].iter().all(|c| {
                c.field("params")
                    .and_then(|p| p.field("feature"))
                    .and_then(|f| f.field("type"))
                    .and_then(Json::text)
                    == Ok("cylinder")
            }) =>
        {
            let (i, _) = operand(stock, block, a)?;
            let (j, _) = operand(stock, block, b)?;
            if i == j {
                return Err("two tilted tools need different entry directions");
            }
            skew::build(stock, block, (a, i), (b, j))
        }
        _ => Err("expected a single drill or an isolated drill pair"),
    }
}
