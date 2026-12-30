//! A round ending on a continuing support has a tangent sector in
//! the terminal plane. Its map may have one simple vertex zero. Preserve
//! the trace. In particular never bisect the zero-angle sector itself.
use super::{profiles::Profiles, *};
use crate::{
    exact::{spline_tensor::index, vector::encode_controls},
    nurbs_volume::WideNurbsVolume,
};

pub(super) type Allowed = Set<(String, [Ratio; 3])>;

/// Carry the transverse contact knot to opposite straight rulings on a
/// comparable physical scale. Otherwise the straight side of a long wall
/// can overtake a short profile between regular span corners. A common
/// clock keeps identical restrictions on all neighbouring parents.
pub(super) fn align(s: &Stock, plan: &Plan, p: &mut Profiles, r: &Q) -> Result<()> {
    // A very small finish against a bevel can fold the far side of the
    // profile even with regular corners. Share a physical contact scale
    // across these planar cells too. Placement still needs certification.
    let runout = plan
        .joints
        .values()
        .any(|j| matches!(j, Joint::Runout { .. }));
    let oblique = s.normals.values().any(|n| !dot(n, n).is_one());
    if !(runout || oblique) || !p.charts.is_empty() || !p.angular.is_empty() {
        return Ok(());
    }
    physical_clock(s, p, r)
}

pub(super) fn physical_clock(s: &Stock, p: &mut Profiles, r: &Q) -> Result<()> {
    for c in &s.view.cells {
        for a in [1, 2, 4] {
            if !(0..8).any(|i| p.arcs.contains_key(&(key([c[i], c[i ^ a]]), c[i]))) {
                continue;
            }
            for i in 0..8 {
                if i & a != 0 {
                    continue;
                }
                let d = difference(&p.vertices[c[i]], &p.vertices[c[i ^ a]]);
                let square = dot(&d, &d);
                while (r * fraction(p.denominator, 1)).pow(2) < square {
                    p.denominator = p
                        .denominator
                        .checked_mul(2)
                        .filter(|n| *n <= i64::MAX / 3)
                        .ok_or("contact knot exceeds rational storage")?;
                }
            }
        }
    }
    Ok(())
}

pub(super) fn prepare(
    s: &Stock,
    plan: &Plan,
    p: &Profiles,
    parents: &mut [WideNurbsVolume],
) -> Result<Allowed> {
    let mut allowed = Set::new();
    let mut ends = Map::new();
    for (&v, joint) in &plan.joints {
        let Joint::Runout { cap } = joint else {
            continue;
        };
        let face = s.topology.cycle[cap];
        let k = face
            .iter()
            .position(|&w| w == v)
            .ok_or("missing runout vertex")?;
        let mut to = [face[(k + 1) % 4], face[(k + 3) % 4]];
        if !p.arcs.contains_key(&(key([v, to[0]]), v)) {
            to.swap(0, 1);
        }
        let profile = p
            .arcs
            .get(&(key([v, to[0]]), v))
            .ok_or("missing runout profile")?;
        if profile.len() == 2 {
            continue;
        } // a bevel leaves a nonzero angle
        let r = key([v, to[1]]);
        let tangent = difference(&p.vertices[to[1]], &p.vertices[v]);
        let h = &profile[1];
        let d = difference(&from_fn(|i| h[i].clone()), &mul(&p.vertices[v], &h[3]));
        if !dot(&d, &tangent).is_positive() || cross(&d, &tangent).iter().any(|x| !x.is_zero()) {
            return Err("unproved tangent runout");
        }
        let parent = s.topology.owners[cap][0];
        let cell = s.view.cells[parent];
        let i = cell
            .iter()
            .position(|&x| x == v)
            .ok_or("missing runout cell")?;
        let at = from_fn(|j| {
            if i & (1 << j) == 0 {
                Ratio::zero()
            } else {
                Ratio::one()
            }
        });
        allowed.insert((parents[parent].id.clone(), at));
        if ends.insert((*cap, r), v).is_some() {
            let along = cell
                .iter()
                .position(|&x| x == to[1])
                .ok_or("missing runout edge")?;
            let across = cell
                .iter()
                .position(|&x| x == to[0])
                .ok_or("missing runout slope")?;
            let axis = |j| match i ^ j {
                1 => Ok(0usize),
                2 => Ok(1),
                4 => Ok(2),
                _ => Err("invalid runout axes"),
            };
            let b = s.topology.boundary[&r]
                .iter()
                .find(|f| *f != cap)
                .ok_or("no continuing side")?;
            let n = &s.normals[b];
            let h = profile.last().ok_or("missing far contact")?;
            let offset = difference(&from_fn(|j| &h[j] / &h[3]), &p.vertices[v]);
            let rise = mul(n, &(dot(n, &offset) / dot(n, n)));
            separate(&mut parents[parent], i, axis(along)?, axis(across)?, &rise)?;
        }
    }
    Ok(allowed)
}

// On the edge between two tangent endpoints linear interpolation of
// the two derivatives would vanish in the normal direction throughout.
// Insert a midpoint and give its first interior control a normal lift
// of one degree step. Only the interior of this planar face changes.
// Its entire rim and all interfaces retain their exact parameterizations.
fn separate(
    p: &mut WideNurbsVolume,
    corner: usize,
    u: usize,
    v: usize,
    rise: &Point3,
) -> Result<()> {
    if p.degrees[u] != 1 || p.shape[u] != 2 || p.degrees[v] < 2 {
        return Err("unsupported joint runout trace");
    }
    *p = p
        .insert_knot(u, Ratio::new(1, 2)?, 1)
        .map_err(|_| "runout midpoint insertion failed")?;
    let mut at = from_fn(|j| {
        if corner & (1 << j) == 0 {
            0
        } else {
            p.shape[j] - 1
        }
    });
    at[u] = 1;
    at[v] = if at[v] == 0 { 1 } else { at[v] - 1 };
    let mut net: Vec<H> = p
        .controls
        .iter()
        .map(|h| h.map(|c| Q::from_integer(c.into())))
        .collect();
    let pole = &mut net[index(p.shape, at)];
    let d = mul(rise, &(&pole[3] / Q::from_integer(p.degrees[v].into())));
    for j in 0..3 {
        pole[j] += &d[j];
    }
    p.controls = encode_controls(&net, [0; 3]).map_err(|e| e.message())?;
    Ok(())
}

pub(super) fn check(mut allowed: Allowed, v: &FittedView) -> Result<()> {
    for s in &v.singular_vertices {
        if !allowed.remove(&(s.parent.clone(), s.point)) {
            return Err("unexpected singular span vertex");
        }
    }
    if allowed.is_empty() {
        Ok(())
    } else {
        Err("missing tangent contact vertex")
    }
}
