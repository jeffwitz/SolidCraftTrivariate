//! Certified branch of interior rolling balls between two adjacent
//! free-form faces. This is a geometric predicate and edits no geometry.
pub mod envelope;
mod frame;
mod isolate;
pub mod section;
pub mod whole;
use frame::Frame;
mod straight;
mod support;
use crate::{
    constraint_system::Ratio,
    exact::{bezier::Q, enclosure::I},
    nurbs_body::WideNurbsBody,
    nurbs_volume::{rational, WideNurbsVolume},
};
use isolate::Pair;
use num_traits::{One, Signed, Zero};
use std::array::from_fn;
use support::{Face, Net};

type V = [I; 3];
type Result<T> = std::result::Result<T, &'static str>;

#[derive(Debug, Clone)]
pub struct ContactArc {
    /// Closed normalized parameter boxes on A and B in station-first order.
    pub parameters: [[[Q; 2]; 2]; 2],
    /// Closed Cartesian enclosures in millimetres, in the original frame.
    pub touches: [[[Q; 2]; 3]; 2],
    pub centers: [[Q; 2]; 3],
    pub radius: Q,
    /// Strict upper bound below one on the weighted iteration norm.
    pub contraction: Q,
}

/// Let k be the station axis, a and b its cyclic successors. The selected
/// edge has coordinates (a,b) at the indicated ends. A has b fixed, B has
/// a fixed. The station is the first contact's normalized k parameter.
/// Require a positive-length subinterval of (0,1) and a radius in mm.
pub fn certify(
    body: &WideNurbsBody,
    parent: &str,
    k: usize,
    upper: [bool; 2],
    station: [Ratio; 2],
    radius: Ratio,
) -> Result<ContactArc> {
    certify_path(body, parent, k, upper, station, radius, 1)?
        .pop()
        .ok_or("missing contact arc")
}

/// Cover the entire requested interval with connected isolating boxes.
/// Return no partial data if any span or continuation fails.
pub fn certify_path(
    body: &WideNurbsBody,
    parent: &str,
    k: usize,
    upper: [bool; 2],
    station: [Ratio; 2],
    radius: Ratio,
    pieces: usize,
) -> Result<Vec<ContactArc>> {
    let Setup {
        frame,
        pair,
        others,
        lo,
        hi,
    } = setup(body, parent, k, upper, station, radius, pieces)?;
    let step = (&hi - &lo) / Q::from_integer(pieces.into());
    let mut previous = None;
    let mut arcs = Vec::with_capacity(pieces);
    let mut start = lo;
    for _ in 0..pieces {
        let u = I(start.clone(), &start + &step);
        let proof = pair.isolate(&u, previous.as_ref())?;
        previous = Some(proof.right);
        start = u.1.clone();
        arcs.push(enclose(
            &u,
            &pair,
            &others,
            &frame,
            proof.bounds,
            proof.contraction,
        )?);
    }
    Ok(arcs)
}

fn enclose(
    u: &I,
    pair: &Pair,
    others: &[Net; 4],
    frame: &Frame,
    x: [I; 6],
    contraction: Q,
) -> Result<ContactArc> {
    let upper = pair.upper;
    let c = from_fn(|i| x[i + 3].clone());
    let first = pair.a.jet([u, &x[0]])?;
    let second = pair.b.jet([&x[1], &x[2]])?;
    if !first.inward(&c, !upper[1]) || !second.inward(&c, upper[0]) {
        return Err("ball orientation is not inward on both supports");
    }
    for f in [&pair.a, &pair.b] {
        f.clearance(&c, from_fn(|_| I(Q::zero(), Q::one())), 6)?;
    }
    for net in others {
        if !net.clear(&c, &frame.metric) {
            return Err("ball clearance from another wall is unproved");
        }
    }
    let interval = |t: &I| [t.0.clone(), t.1.clone()];
    let world = |p: &V| frame.world(p);
    Ok(ContactArc {
        parameters: [
            [interval(u), interval(&x[0])],
            [interval(&x[1]), interval(&x[2])],
        ],
        touches: [world(&first.p), world(&second.p)],
        centers: world(&c),
        radius: frame.radius.clone(),
        contraction,
    })
}

struct Setup {
    frame: Frame,
    pair: Pair,
    others: [Net; 4],
    lo: Q,
    hi: Q,
}
fn setup(
    body: &WideNurbsBody,
    parent: &str,
    k: usize,
    upper: [bool; 2],
    station: [Ratio; 2],
    radius: Ratio,
    pieces: usize,
) -> Result<Setup> {
    if !(1..=crate::exact::spline::MAX_EXTRACTED_CELLS).contains(&pieces) {
        return Err("invalid contact path budget");
    }
    let [lo, hi] = station.map(rational);
    let r = rational(radius);
    if k >= 3 || !r.is_positive() || !lo.is_positive() || hi >= Q::one() || lo >= hi {
        return Err("invalid edge axis, station interval or radius");
    }
    let v = super::trihedral::certified_parent(body, parent)?;
    if v.shape != v.degrees.map(|d| d + 1) {
        return Err("rolling contact needs a single source span");
    }
    let [a, b] = [(k + 1) % 3, (k + 2) % 3];
    let frame = Frame::new(v, r)?;
    let face = |axes, end| Net::face(v, axes, end, &frame);
    let pair = Pair {
        a: Face::new(face([k, a, b], upper[1]), &frame.metric)?,
        b: Face::new(face([k, b, a], upper[0]), &frame.metric)?,
        upper,
    };
    let others = [
        face([a, b, k], false),
        face([a, b, k], true),
        face([k, a, b], !upper[1]),
        face([k, b, a], !upper[0]),
    ];
    Ok(Setup {
        frame,
        pair,
        others,
        lo,
        hi,
    })
}
