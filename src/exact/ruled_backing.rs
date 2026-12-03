//! Recess a planar strip of a ruled side layer while retaining its inner
//! faces and both axial endpoints. This is a backing construction only.
use super::{bezier::Q, spline_tensor, vector::encode_homogeneous_q};
use crate::{
    bracket::BracketBlock,
    constraint_system::Ratio,
    geometric_orientation_certificate::{certify_geometric_orientation, InteriorOrientation},
    nurbs_body::NurbsBody,
    nurbs_volume::{rational, NurbsVolume},
};
use num_traits::{One, Zero};

#[derive(Debug)]
pub struct SideBacking {
    pub body: NurbsBody,
    /// Two end ramps per recessed support. Parameters are (across, inward,
    /// height), inherited from the source side. The middle layer is left
    /// free for the blind pocket and its backing transition.
    pub ramps: Vec<BracketBlock>,
    pub supports: Vec<String>,
}

fn greville(p: &NurbsVolume, axis: usize, i: usize) -> Q {
    let n = p.degrees[axis];
    p.knots[axis][i + 1..=i + n]
        .iter()
        .map(|x| rational(*x))
        .sum::<Q>()
        / Q::from_integer(n.into())
}

fn active_ends(
    parent: &NurbsVolume,
    normal: usize,
    level: &Q,
    band: [Ratio; 4],
) -> Result<[bool; 2], &'static str> {
    let d = parent.domain().map_err(|_| "invalid backing parent")?;
    let mut matched = [false; 2];
    for i in [0, 1] {
        let coords = |w| {
            parent
                .evaluate([d[0][i], d[1][0], w])
                .map(|e| e.point[normal].clone())
                .map_err(|_| "backing support interval outside parent")
        };
        matched[i] = coords(band[0])? == *level && coords(band[3])? == *level;
    }
    Ok(matched)
}

/// The caller supplies one ordered chart frame (across, inward, height) and
/// a common axial parameter interval: ramp up, constant setback, ramp down.
/// A positive signed displacement moves towards smaller world coordinates.
/// The returned body still has its original topology; a complete pocket
/// transaction must replace the exposed backing regions and attach the ramps.
pub fn recess_side_layer(
    current: &NurbsBody,
    layer_ids: &[String],
    normal: usize,
    level: &Q,
    displacement: &Q,
    band: [Ratio; 4],
) -> Result<SideBacking, &'static str> {
    if normal >= 3
        || displacement.is_zero()
        || band.windows(2).any(|p| rational(p[0]) >= rational(p[1]))
    {
        return Err("invalid ruled backing size or interval");
    }
    let mut body = current.clone();
    let mut ramps = Vec::new();
    let mut supports = Vec::new();
    for id in layer_ids {
        let parent = current.parent(id)?;
        let ends = active_ends(parent, normal, level, band)?;
        if ends == [false, false] {
            continue;
        }
        let (edited, slabs) = recess_parent(parent, normal, level, displacement, band, ends)?;
        if ends == [true, true] {
            supports.push(id.clone());
            ramps.extend(slabs);
        }
        let slot = body
            .parents
            .iter_mut()
            .find(|p| p.id == *id)
            .ok_or("missing ruled backing parent")?;
        *slot = edited;
    }
    if supports.is_empty() {
        return Err("no complete planar ruled side in backing layer");
    }
    body.validate_interface_orientation()?;
    body.validate_structure()?;
    Ok(SideBacking {
        body,
        ramps,
        supports,
    })
}

fn recess_parent(
    parent: &NurbsVolume,
    normal: usize,
    level: &Q,
    displacement: &Q,
    band: [Ratio; 4],
    ends: [bool; 2],
) -> Result<(NurbsVolume, Vec<BracketBlock>), &'static str> {
    if parent.degrees[1] != 1 || parent.shape[1] != 2 || parent.shape[0] != parent.degrees[0] + 1 {
        return Err("backing requires a single ruled cross-section span");
    }
    let mut refined = parent.clone();
    let knots = &parent.knots[2];
    if [band[0], band[3]]
        .iter()
        .any(|k| knots.iter().filter(|v| *v == k).count() < parent.degrees[2])
        || knots
            .iter()
            .any(|&v| rational(v) > rational(band[0]) && rational(v) < rational(band[3]))
    {
        return Err("backing interval must span one source Bezier piece");
    }
    for k in [band[1], band[2]] {
        refined = refined
            .insert_knot(2, k, refined.degrees[2])
            .map_err(|_| "backing knot insertion exceeds storage")?;
    }
    let mut net: Vec<_> = refined
        .controls
        .iter()
        .map(|a| a.map(|v| Q::from_integer(v.into())))
        .collect();
    let [a, b, c, d] = band.map(rational);
    let mut gauge = None;
    for i in 0..refined.shape[0] {
        let t = Q::new(i.into(), refined.degrees[0].into());
        let factor = match ends {
            [true, true] => Q::one(),
            [false, true] => t,
            [true, false] => Q::one() - t,
            _ => Q::zero(),
        };
        for k in 0..refined.shape[2] {
            let z = greville(&refined, 2, k);
            if z < a || z > d {
                continue;
            }
            let h = &mut net[spline_tensor::index(refined.shape, [i, 0, k])];
            if (ends == [true, true]
                || (i == 0 && ends[0])
                || (i + 1 == refined.shape[0] && ends[1]))
                && h[normal] != level * &h[3]
            {
                return Err("backing side does not stay on the selected plane");
            }
            if gauge.as_ref().is_some_and(|w| w != &h[3]) {
                return Err("backing outer chart has varying weights");
            }
            gauge = Some(h[3].clone());
            let axial = if z < b {
                (&z - &a) / (&b - &a)
            } else if z > c {
                (&d - &z) / (&d - &c)
            } else {
                Q::one()
            };
            let shift = displacement * &h[3] * &factor * axial;
            h[normal] -= shift;
        }
    }
    let edited = refined
        .replace_controls_exact(&net)
        .map_err(|_| "backing controls exceed integer storage")?;
    let spans = edited
        .extract_bezier()
        .map_err(|_| "backing span extraction failed")?;
    let mut ramps = Vec::new();
    for s in spans
        .into_iter()
        .filter(|s| rational(s.domain[2][0]) >= a && rational(s.domain[2][1]) <= d)
    {
        let block = &s.block;
        if certify_geometric_orientation(block.degrees, &block.controls).orientation
            != InteriorOrientation::Positive
        {
            return Err("backing span orientation uncertified");
        }
        if ends == [true, true] && (s.domain[2][0] == band[0] || s.domain[2][1] == band[3]) {
            ramps.push(end_ramp(block, normal, level)?);
        }
    }
    Ok((edited, ramps))
}

fn end_ramp(back: &BracketBlock, normal: usize, level: &Q) -> Result<BracketBlock, &'static str> {
    let shape = back.degrees.map(|x| x + 1);
    let mut qnet = Vec::with_capacity(back.controls.len());
    for [i, v, k] in spline_tensor::coordinates(shape) {
        let mut h = back.controls[spline_tensor::index(shape, [i, 0, k])]
            .map(|x| Q::from_integer(x.into()));
        if v == 0 {
            h[normal] = level * &h[3];
        }
        qnet.push(h);
    }
    let controls = encode_homogeneous_q(&qnet)?;
    let cert = certify_geometric_orientation(back.degrees, &controls);
    if cert.orientation != InteriorOrientation::Positive || cert.singular_boundary.is_empty() {
        return Err("ruled backing end ramp is not a certified wedge");
    }
    Ok(BracketBlock {
        id: format!("{}:backing-ramp", back.id),
        degrees: back.degrees,
        controls,
    })
}
