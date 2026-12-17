//! An exact triangular fan extruded along one selected straight edge.
//! No trimmed surfaces or pre-existing volume partition.
use super::*;
use crate::{
    edge_ops::{EdgeOperation, RationalMeasure},
    exact::polynomial::rational_sqrt,
    section_patches::{through_cut::validate_pocket_frame, PocketFrame},
};
type P = [Q; 2];

fn difference(a: &P, b: &P) -> P {
    std::array::from_fn(|i| &a[i] - &b[i])
}
fn left(a: &P, b: &P, p: &P) -> bool {
    let [x, y] = difference(b, a);
    let [u, v] = difference(p, a);
    x * v > y * u
}
fn contact(p: &P, v: &P, r: RationalMeasure) -> Result<P> {
    if !r.is_positive() {
        return Err("sector_distance");
    }
    let d = Q::new(r.numerator.into(), r.denominator.into());
    let length =
        rational_sqrt(&(&v[0] * &v[0] + &v[1] * &v[1])).ok_or("sector_irrational_length")?;
    if length <= d {
        return Err("sector_clearance");
    }
    Ok(std::array::from_fn(|i| &p[i] + &v[i] * &d / &length))
}

// The retained chord polygon must be strictly convex and contain the
// fan centre. The circular segment lies inside the original corner.
fn layout(p: &[P], i: usize, op: EdgeOperation) -> Result<(P, Vec<P>)> {
    let n = p.len();
    if i >= n || n < 3 {
        return Err("sector_vertex");
    }
    let origin = &p[i];
    let prev = difference(&p[(i + n - 1) % n], origin);
    let next = difference(&p[(i + 1) % n], origin);
    if !(&prev[0] * &next[0] + &prev[1] * &next[1]).is_zero() {
        return Err("sector_angle");
    }
    let (a, b) = match op {
        EdgeOperation::Fillet { radius_mm: r } => (r, r),
        EdgeOperation::Chamfer {
            setback_first_mm: a,
            setback_second_mm: b,
        } => (a, b),
    };
    let a = contact(origin, &prev, a)?;
    let b = contact(origin, &next, b)?;
    let centre = std::array::from_fn(|k| &a[k] + &b[k] - &origin[k]);
    let mut rim = vec![a, b];
    rim.extend((1..n).map(|k| p[(i + k) % n].clone()));
    for poly in [p, rim.as_slice()] {
        for j in 0..poly.len() {
            let k = (j + 1) % poly.len();
            let inside = |v: &P| left(&poly[j], &poly[k], v);
            if !inside(&centre)
                || poly
                    .iter()
                    .enumerate()
                    .any(|(t, v)| t != j && t != k && !inside(v))
            {
                return Err("sector_not_interior");
            }
        }
    }
    Ok((centre, rim))
}

// Coefficients in total degree three for (u,v)=(s-r,r).
// The radial trace of the round at u=0 is v(1+v)/(1+v²).
// The next triangle uses exactly that trace on its incoming side.
fn coordinate(a: usize, b: usize, round: bool, sector: usize) -> [Q; 3] {
    let one = Q::one();
    let lin = |i: usize| Q::new(i.into(), 3.into());
    let square = |i: usize| Q::new((i * i - i).into(), 6.into());
    let (u, v) = (lin(a), lin(b));
    match (round, sector) {
        (true, 0) => {
            let uv = Q::new((a * b).into(), 6.into());
            [u + &uv, v + uv + square(b), one + square(b)]
        }
        (true, 1) => [u + square(a), v, one + square(a)],
        _ => [u, v, one],
    }
}

/// The selected vertex and its two cyclic neighbours identify the edge.
/// The extrusion is in the positive normal of a right-handed sketch frame.
/// Chamfer setbacks follow the incoming and outgoing sketch sides.
pub fn extrude_corner(
    p: &[P],
    vertex: usize,
    frame: &PocketFrame,
    depth: &Q,
    op: EdgeOperation,
    budget: usize,
) -> Result<Spline> {
    validate_pocket_frame(frame)?;
    if depth <= &Q::zero() {
        return Err("sector_depth");
    }
    if p.len() >= budget {
        return Err("post_cell_budget");
    }
    let (centre, rim) = layout(p, vertex, op)?;
    let round = matches!(op, EdgeOperation::Fillet { .. });
    let mut m = Mesh {
        elements: vec![],
        faces: vec![],
        points: vec![],
    };
    for k in 0..rim.len() {
        let next = (k + 1) % rim.len();
        let a = difference(&rim[k], &centre);
        let b = difference(&rim[next], &centre);
        m.elements.push(Element {
            parent: k,
            kind: Kind::Prism { right: false },
            window: std::array::from_fn(|_| [Q::zero(), Q::one()]),
            first: m.points.len(),
        });
        m.faces.push(Face::new(k, next, 1));
        for i in 0..4 {
            for j in 0..=i {
                let [x, y, w] = coordinate(i - j, j, round, k);
                let xy = |t: usize| &centre[t] + (&x * &a[t] + &y * &b[t]) / &w;
                for z in 0..4 {
                    let point = [xy(0), xy(1), depth * Q::new(z.into(), 3.into())];
                    let [u, v, r] = super::super::world_point(frame, &point);
                    m.points.push([u * &w, v * &w, r * &w, w.clone()]);
                }
            }
        }
    }
    m.extract()
}
