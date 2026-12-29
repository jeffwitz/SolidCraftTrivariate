//! Resolve named Cartesian planes on the audited complex. Host face signs
//! refer to the generating solid, including the tool in a subtraction.
use super::*;
use crate::{
    constraint_system::Ratio,
    edge_ops::rolling::{apply, Request},
    exact::bezier::Q,
    nurbs_interface::BoundaryRegion,
    nurbs_volume::WideNurbsVolume,
};
use num_traits::{One, Zero};

pub(super) fn plane(role: &str) -> Option<(usize, bool)> {
    match role.as_bytes() {
        [s @ (b'+' | b'-'), a @ b'x'..=b'z'] => Some((usize::from(a - b'x'), *s == b'+')),
        _ => None,
    }
}

// Select the actual outer parent side, independent of signed permutations
// between the world frame and the patch. Check the entire homogeneous net.
fn on_side(v: &WideNurbsVolume, side: &BoundaryRegion, dim: usize, high: bool, x: &Q) -> bool {
    let a = side.axis;
    let stride = v.shape[a + 1..].iter().product::<usize>();
    let end = if side.upper { v.shape[a] - 1 } else { 0 };
    v.controls.iter().enumerate().all(|(i, h)| {
        let d = Q::new(h[dim].into(), h[3].into());
        if (i / stride) % v.shape[a] == end {
            d == *x
        } else if high {
            d < *x
        } else {
            d > *x
        }
    })
}

fn exterior(body: &WideNurbsBody, pick: &Pick) -> Result<Option<(usize, usize, [bool; 2])>> {
    let Some(at) = pick.at.as_ref() else {
        return Ok(None);
    };
    let mut found = None;
    for (id, v) in body.parents.iter().enumerate() {
        let mut sides = [None; 3];
        for (op, role) in &pick.faces {
            let Some((dim, high)) = plane(role) else {
                return Ok(None);
            };
            for w in &body.boundary_regions {
                let r = &w.region;
                if r.parent_id != v.id
                    || w.lineage.field("operation_id").and_then(Json::text) != Ok(op)
                    || w.lineage
                        .field("role")
                        .and_then(Json::text)
                        .is_ok_and(|s| matches!(s, "through_wall" | "pocket_wall" | "pocket_floor"))
                {
                    continue;
                }
                if r.domain != [[Ratio::zero(), Ratio::one()]; 2]
                    || !on_side(v, r, dim, high, &at[dim])
                {
                    continue;
                }
                if sides[r.axis].replace(r.upper).is_some() {
                    return Err("duplicate incident side");
                }
            }
        }
        let Some(k) = sides.iter().position(Option::is_none) else {
            continue;
        };
        let (Some(a), Some(b)) = (sides[(k + 1) % 3], sides[(k + 2) % 3]) else {
            continue;
        };
        // Strict interior witness on the straight edge between its original ends.
        let mut indices = [0; 3];
        for i in 0..3 {
            if sides[i] == Some(true) {
                indices[i] = v.shape[i] - 1
            }
        }
        let at_station = |i| {
            let mut j = indices;
            j[k] = i;
            let h = v.controls[crate::exact::spline_tensor::index(v.shape, j)];
            [0, 1, 2].map(|d| Q::new(h[d].into(), h[3].into()))
        };
        let (start, end) = (at_station(0), at_station(v.shape[k] - 1));
        let Some(d) = (0..3).find(|&j| start[j] != end[j]) else {
            continue;
        };
        let t = (&at[d] - &start[d]) / (&end[d] - &start[d]);
        if t <= Q::zero()
            || t >= Q::one()
            || !(0..3).all(|j| &start[j] + &t * (&end[j] - &start[j]) == at[j])
        {
            continue;
        }
        if found.replace((id, k, [a, b])).is_some() {
            return Err("ambiguous full edge");
        }
    }
    Ok(found)
}

pub(crate) enum FirstPass {
    Compact,
    Local,
    Placed(WideNurbsBody),
}

impl FloorRound {
    pub(super) fn profile_edges(&self, axis: usize) -> bool {
        self.edits.first().is_some_and(|(_, picks)| {
            picks.iter().all(|p| {
                p.owners.len() == 1
                    && p.faces
                        .iter()
                        .all(|f| plane(&f.1).is_some_and(|(a, _)| a != axis))
            })
        })
    }

    /// End treatments lie on one axial plane and one section side.
    /// This also covers a cap united across adjacent additive or
    /// subtractive tools. The two owners can differ on its perimeter.
    pub(super) fn section_rims(&self, axis: usize) -> bool {
        self.edits.first().is_some_and(|(_, picks)| {
            picks.iter().all(|p| {
                let [(_,a),(_,b)] = p.faces.as_slice() else { return false; };
                matches!((plane(a),plane(b)), (Some((u,_)),Some((v,_))) if (u == axis) != (v == axis))
            })
        })
    }

    /// Try the primary compact section for any upright selection on one
    /// generating side set. Alternative clocks and frame symmetries remain
    /// behind local placement, regardless of perimeter closure.
    pub(crate) fn first_pass(&self, body: &WideNurbsBody) -> FirstPass {
        let [(finish, picks)] = self.edits.as_slice() else {
            return FirstPass::Compact;
        };
        if !self.profile_edges(2) {
            return FirstPass::Compact;
        }
        if let Ok(placed) = super::upright::build(body, &self.prefix, finish, picks, false) {
            return FirstPass::Placed(placed);
        }
        FirstPass::Local
    }
}

pub(super) fn evaluate(edit: &FloorRound, body: &WideNurbsBody) -> Result<WideNurbsBody> {
    let Some((first, picks)) = edit.edits.first() else {
        return Err("empty finish sequence");
    };
    if edit.edits.len() == 1 {
        if let [p] = picks.as_slice() {
            if !first.bevel {
                if let Some((id, k, upper)) = exterior(body, p)? {
                    let result = apply(
                        body,
                        Request::Whole {
                            parent: &body.parents[id].id,
                            axis: k,
                            upper,
                            radius: first.size,
                            spans: [1, 2],
                            operation: &first.operation,
                        },
                    )?;
                    if !result.max_deviation_mm.is_zero() {
                        return Err("history requires exact straight contact");
                    }
                    return Ok(result.body);
                }
            }
        }
    }
    if picks.iter().all(|p| {
        super::upright::witness(body, p).is_ok()
            && p.faces
                .iter()
                .all(|(_, r)| plane(r).is_some_and(|(a, _)| a < 2))
    }) {
        let rounded = super::upright::build(body, &edit.prefix, first, picks, true)?;
        if edit.edits.len() == 1 {
            return Ok(rounded);
        }
        return replay(&rounded, &edit.edits[1..], false, None);
    }
    match replay(body, &edit.edits, false, None) {
        Err(original) if edit.edits.len() == 1 => {
            super::super::floor_round::connected(body, first, picks).map_err(|_| original)
        }
        result => result,
    }
}
