//! Two extruded charts meet along an automatic cut through a convex edge.
//! Relocate only that seam. Preserve the opposite wall's full parameter map.
use super::super::straight;
use super::*;
use crate::{
    exact::{bezier, polynomial::rational_sqrt, vector::dot3_q},
    json::{object, Json},
    nurbs_interface::{reversed, source_tangent, tangent_axes, BoundaryRegion},
    nurbs_volume::{rational, stored_ratio},
    section_patches::certify_regular_spans,
};
use num_traits::One;
type Point = [Q; 3];
type H = [Q; 4];
const UNIT: [Ratio; 2] = [Ratio::zero(), Ratio::one()];

struct Side<'a> {
    parent: &'a WideNurbsVolume,
    // Across the seam, inward from the exterior wall, along the edge.
    axes: [usize; 3],
    reverse: [bool; 3],
    wall: usize,
    origin: Point,
    extrusion: Point,
    offset: Point,
    cut: Q,
}

fn sub(a: &Point, b: &Point) -> Point {
    from_fn(|i| &a[i] - &b[i])
}

fn vertex(v: &WideNurbsVolume, axes: [usize; 3], rev: [bool; 3], bits: [usize; 3]) -> Point {
    let mut at = [0; 3];
    for i in 0..3 {
        at[axes[i]] = bits[i] ^ usize::from(rev[i]);
    }
    let h = v.controls[index(v.shape, at)];
    from_fn(|j| Q::new(h[j].into(), h[3].into()))
}

fn prism<'a>(
    b: &'a WideNurbsBody,
    s: &BoundaryRegion,
    k: usize,
    wall_end: bool,
    back: bool,
    r: &Q,
) -> Result<Side<'a>> {
    let v = b.parent(&s.parent_id)?;
    if s.domain != [UNIT; 2]
        || v.shape != [2; 3]
        || v.controls.iter().any(|h| h[3] != v.controls[0][3])
        || v.knots
            .iter()
            .any(|a| a != &[UNIT[0], UNIT[0], UNIT[1], UNIT[1]])
    {
        return Err("shared fillet requires two complete unit prism sides");
    }
    let axes = [s.axis, 3 - s.axis - k, k];
    let rev = [s.upper, wall_end, back];
    let owner = |axis, upper| {
        b.boundary_regions
            .iter()
            .position(|f| {
                f.region.parent_id == v.id
                    && f.region.axis == axis
                    && f.region.upper == upper
                    && f.region.domain == [UNIT; 2]
            })
            .ok_or("shared fillet needs an exterior wall and two free ends")
    };
    let wall = owner(axes[1], wall_end)?;
    for end in [true, false] {
        owner(k, end)?;
    }
    let p = |i, j, z| vertex(v, axes, rev, [i, j, z]);
    let origin = p(0, 0, 0);
    let extrusion = sub(&p(0, 0, 1), &origin);
    for i in 0..2 {
        for j in 0..2 {
            if sub(&p(i, j, 1), &p(i, j, 0)) != extrusion
                || !dot3_q(&sub(&p(i, j, 0), &origin), &extrusion).is_zero()
            {
                return Err("shared fillet needs a straight normal extrusion");
            }
        }
    }
    let arm = sub(&p(1, 0, 0), &origin);
    let length = rational_sqrt(&dot3_q(&arm, &arm)).ok_or("irrational wall length")?;
    let diagonal = sub(&p(0, 1, 0), &origin);
    if &length <= r || dot3_q(&diagonal, &arm) <= r * &length {
        return Err("insufficient setback beyond the rolling contact");
    }
    let cut = r / length;
    Ok(Side {
        parent: v,
        axes,
        reverse: rev,
        wall,
        origin,
        extrusion,
        offset: arm.map(|x| x * &cut),
        cut,
    })
}

// Always order the two halves by the stored correspondence, even when
// the selection arrived from its second parent.
fn incident<'a>(
    b: &'a WideNurbsBody,
    id: &str,
    k: usize,
    upper: [bool; 2],
    r: &Q,
) -> Result<[Side<'a>; 2]> {
    let hit = |s: &BoundaryRegion| {
        s.parent_id == id && s.axis != k && s.upper == upper[(s.axis + 2 - k) % 3]
    };
    let mut seams = b
        .interfaces
        .iter()
        .filter(|x| hit(&x.first) || hit(&x.second));
    let seam = seams.next().ok_or("missing shared rolling seam")?;
    if seams.next().is_some() || seam.first.parent_id == seam.second.parent_id {
        return Err("ambiguous shared rolling seam");
    }
    let first = hit(&seam.first);
    let o = seam.orientation;
    let [a, bx] = [&seam.first, &seam.second].map(|s| tangent_axes(s.axis));
    let i = if first {
        usize::from(a[1] == k)
    } else {
        source_tangent(o, usize::from(bx[1] == k))
    };
    let j = source_tangent(o, i);
    let wall = if first { a[1 - i] } else { bx[1 - j] };
    let end = upper[(wall + 2 - k) % 3];
    let flip = reversed(o, 1 - i);
    let left = prism(b, &seam.first, a[i], end ^ (!first && flip), false, r)?;
    let right = prism(
        b,
        &seam.second,
        bx[j],
        end ^ (first && flip),
        reversed(o, i),
        r,
    )?;
    if left.origin != right.origin
        || left.extrusion != right.extrusion
        || !dot3_q(&left.offset, &right.offset).is_zero()
    {
        return Err("shared fillet needs perpendicular walls with coincident ends");
    }
    Ok([left, right])
}

impl Side<'_> {
    fn homogeneous(&self, i: usize, j: usize) -> H {
        let p = vertex(self.parent, self.axes, self.reverse, [i, j, 0]);
        from_fn(|a| if a == 3 { Q::one() } else { p[a].clone() })
    }
    // A quartic is sufficient for a linear opposite rail times the
    // cubic denominator. The lateral coordinate remains affine.
    fn rewrite(&self, arc: &[H]) -> Result<(WideNurbsVolume, Ratio)> {
        let [i, j, k] = self.axes;
        let (near, far) =
            bezier::split(&[self.homogeneous(0, 1), self.homogeneous(1, 1)], &self.cut);
        let factor = bernstein_to_power(&arc.iter().map(|p| p[3].clone()).collect::<Vec<_>>());
        let mut rails = [
            bezier::elevate(arc, 4)?,
            bezier::multiply_polynomial(&near, &factor, 4)?,
        ];
        let contact = arc.last().ok_or("missing arc end")?.clone();
        for (rail, tail) in rails
            .iter_mut()
            .zip([vec![contact, self.homogeneous(1, 0)], far])
        {
            let line = bezier::elevate(&tail, 4)?;
            if rail.last() != line.first() {
                return Err("incompatible arc endpoint gauge");
            }
            rail.extend(line.into_iter().skip(1));
            if self.reverse[0] {
                rail.reverse()
            }
        }
        let mut shape = self.parent.shape;
        let mut degrees = self.parent.degrees;
        let mut knots = self.parent.knots.clone();
        shape[i] = rails[0].len();
        degrees[i] = 4;
        let cut = stored_ratio(if self.reverse[0] {
            Q::one() - &self.cut
        } else {
            self.cut.clone()
        })
        .map_err(|_| "contact knot overflow")?;
        knots[i] = [[UNIT[0]; 5].as_slice(), &[cut; 4], &[UNIT[1]; 5]].concat();
        let net = coordinates(shape)
            .map(|p| {
                let mut h = rails[p[j] ^ usize::from(self.reverse[1])][p[i]].clone();
                if (p[k] == 1) != self.reverse[2] {
                    let w = h[3].clone();
                    for a in 0..3 {
                        h[a] += &self.extrusion[a] * &w;
                    }
                }
                h
            })
            .collect::<Vec<_>>();
        let v = WideNurbsVolume::from_exact(self.parent.id.clone(), degrees, knots, shape, &net)
            .map_err(|_| "shared rolling volume cannot be encoded")?;
        Ok((v, cut))
    }
}

pub(super) fn construct(
    b: &WideNurbsBody,
    id: &str,
    k: usize,
    end: [bool; 2],
    radius: Ratio,
    op: &str,
) -> Result<RoundedStock> {
    if k >= 3 || radius.numerator() <= 0 || !b.embedded_edges.is_empty() {
        return Err("invalid axis, radius or embedded treatment on shared stock");
    }
    b.validate_structure()?;
    b.validate_interface_orientation()?;
    certify_regular_spans(b)?;
    let sides = incident(b, id, k, end, &rational(radius))?;
    let offsets = from_fn(|i| sides[i].offset.clone());
    let arc = straight::quarter(&sides[0].origin, &offsets);
    let (mut left, right) = bezier::split(&arc, &Q::new(1.into(), 2.into()));
    left.reverse();
    let sources = Json::Array(
        sides
            .iter()
            .map(|s| b.boundary_regions[s.wall].lineage.clone())
            .collect(),
    );
    let mut body = b.clone();
    for (s, half) in sides.iter().zip([left, right]) {
        let (v, cut) = s.rewrite(&half)?;
        let slot = body
            .parents
            .iter_mut()
            .find(|p| p.id == s.parent.id)
            .ok_or("lost rolling parent")?;
        *slot = v;
        let wall = &mut body.boundary_regions[s.wall];
        wall.metadata = trihedral::metadata(wall);
        let mut round = wall.clone();
        let axis = usize::from(s.axes[0] > s.axes[2]);
        let start = usize::from(s.reverse[0]);
        wall.region.domain[axis][start] = cut;
        round.region.domain[axis][1 - start] = cut;
        round.feature = format!("{op}/rolling_surface");
        round.metadata = object([]);
        round.lineage = object([
            ("operation_id", Json::String(op.into())),
            ("role", Json::String("rolling_surface".into())),
            ("sources", sources.clone()),
        ]);
        body.boundary_regions.push(round);
    }
    body.validate_structure()?;
    body.validate_interface_orientation()?;
    certify_regular_spans(&body)?;
    Ok(RoundedStock {
        body,
        max_deviation_mm: Q::zero(),
    })
}
