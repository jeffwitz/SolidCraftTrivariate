//! Fill a reentrant segment of an isolated transverse passage.
//! Coordinates in the added chart are across, vertical and along the rail.
use super::*;
use crate::{
    constraint_system::Ratio,
    incidence::Orientation,
    nurbs_body::geometry::stored,
    nurbs_interface::{BoundaryRegion, VolumeInterface},
};
use contour::q;
type Point = [Q; 3];
type Face = DesignBoundaryRegion;
fn plain(body: &NurbsBody, f: &Face) -> Result<bool> {
    let p = body.parent(&f.region.parent_id)?;
    Ok(p.shape == [2; 3]
        && p.controls.iter().all(|a| a[3] == p.controls[0][3])
        && p.domain().map_err(|_| "passage_domain")? == [[Ratio::zero(), Ratio::one()]; 3])
}
pub(crate) fn pick(
    body: &NurbsBody,
    a: &Face,
    b: &Face,
    ends: [[f64; 3]; 2],
) -> Result<Option<[String; 3]>> {
    let (f, s) = if a.region.axis == 2 { (a, b) } else { (b, a) };
    if f.feature != s.feature
        || f.region.axis != 2
        || s.region.axis != 0
        || ![f, s]
            .iter()
            .all(|x| x.lineage.field("role").and_then(Json::text) == Ok("pocket_wall"))
    {
        return Ok(None);
    }
    // A coplanar STEP face reports the first member of its group.
    // Recover the member of that same design entity carrying both ends.
    let mut matched = None;
    for f in body.boundary_regions.iter().filter(|r| {
        r.feature == f.feature
            && r.lineage == f.lineage
            && r.region.axis == 2
            && r.region.upper == f.region.upper
    }) {
        if !plain(body, f)? {
            continue;
        }
        let e = crate::tolerance::host_match(crate::tolerance::QUANTUM)?;
        let tol = e.numerator as f64 / e.denominator as f64;
        let p = body.parent(&f.region.parent_id)?;
        let mut expected = [[0.; 3]; 2];
        for (k, pt) in expected.iter_mut().enumerate() {
            let h =
                p.controls[4 * usize::from(!s.region.upper) + 2 * k + usize::from(f.region.upper)];
            *pt = std::array::from_fn(|i| h[i] as f64 / h[3] as f64);
        }
        if ![0, 1].iter().any(|&flip| {
            (0..2).all(|k| {
                (0..3)
                    .map(|i| (ends[k][i] - expected[k ^ flip][i]).powi(2))
                    .sum::<f64>()
                    <= tol * tol
            })
        }) {
            continue;
        }
        if matched
            .replace([
                f.feature.clone(),
                f.region.parent_id.clone(),
                s.region.parent_id.clone(),
            ])
            .is_some()
        {
            return Err("passage_ambiguous_wall");
        }
    }
    matched.map(Some).ok_or("passage_edge_mismatch")
}

// Homogeneous biquadratic section. The two outside curves are halves
// of the same quadrant, meeting at (1/5,2/5). The other two edges
// parameterize straight contact intervals linearly, including their gauge.
fn section() -> [[i64; 3]; 9] {
    [
        [0, 0, 80],
        [0, 40, 85],
        [0, 90, 90],
        [40, 0, 80],
        [8, 8, 80],
        [0, 60, 90],
        [80, 0, 80],
        [40, 0, 80],
        [20, 40, 100],
    ]
}
fn point(p: &NurbsVolume, i: usize) -> Point {
    let h = p.controls[i];
    std::array::from_fn(|j| q(h[j]) / q(h[3]))
}

pub(crate) fn apply(body: &NurbsBody, key: &[String; 3], op: EdgeOperation) -> Result<NurbsBody> {
    let [r, z] = sizes(op)?;
    if !matches!(op, EdgeOperation::Fillet { .. }) {
        return Err("passage_fillet_only");
    }
    let locate = |id: &str, axis| {
        let mut candidates = body.boundary_regions.iter().enumerate().filter(|(_, f)| {
            f.feature == key[0]
                && f.region.parent_id == id
                && f.region.axis == axis
                && f.lineage.field("role").and_then(Json::text) == Ok("pocket_wall")
        });
        let (i, f) = candidates.next().ok_or("passage_missing_wall")?;
        if candidates.next().is_some() || (axis == 2 && !plain(body, f)?) {
            return Err("passage_ambiguous_wall");
        }
        Ok((i, f))
    };
    let (fi, f) = locate(&key[1], 2)?;
    let (si, s) = locate(&key[2], 0)?;
    let full = [Ratio::zero(), Ratio::one()];
    if f.region.domain != [full; 2] || s.region.domain[0] != full {
        return Err("passage_not_full_segment");
    }
    let fu = f.region.upper;
    let su = !s.region.upper;
    let p = body.parent(&key[1])?;
    let wall = body.parent(&key[2])?;
    let base = |k| point(p, 4 * usize::from(su) + 2 * k + usize::from(fu));
    let across = |k| {
        let a = base(k);
        let b = point(p, 4 * usize::from(!su) + 2 * k + usize::from(fu));
        std::array::from_fn::<_, 3, _>(|i| &b[i] - &a[i])
    };
    let axis = (0..2)
        .find(|&i| !across(0)[i].is_zero())
        .ok_or("passage_width")?;
    let dir = 1 - axis;
    let widths = [0, 1].map(|k| across(k)[axis].abs());
    let fraction = &r / &widths[1];
    let ends = s.region.domain[1];
    let wall_z = |t| {
        wall.evaluate([full[usize::from(s.region.upper)], full[0], t])
            .map(|e| e.point[2].clone())
            .map_err(|_| "passage_wall")
    };
    let height = (wall_z(ends[1])? - wall_z(ends[0])?) / (rational(ends[1]) - rational(ends[0]));
    if height <= Q::zero()
        || fraction >= Q::one()
        || z >= &height * (rational(s.region.domain[1][1]) - rational(s.region.domain[1][0]))
    {
        return Err("passage_clearance");
    }
    let length = (&base(1)[dir] - &base(0)[dir]).abs();
    if length.is_zero()
        || base(0)[2] != base(1)[2]
        || (0..2)
            .any(|k| !across(k)[dir].is_zero() || !across(k)[2].is_zero() || widths[k].is_zero())
    {
        return Err("passage_frame");
    }
    // Width varies affinely. Bound the horizontal deviation from a
    // constant normal-radius sweep by triangle inequality and
    // sqrt(1+slope²)-1 <= slope²/2.
    let slope = (&base(1)[axis] - &base(0)[axis]) / length;
    let bound = (&fraction * &widths[0] - &r).abs() + &r * &slope * &slope / q(2);
    let tol = crate::tolerance::APPROX;
    if bound > Q::new(tol.numerator.into(), tol.denominator.into()) {
        return Err("passage_radius_bound");
    }
    let flip = fu != su;
    let net = chart_net(base, across, axis, flip, fu, &fraction, &z);
    attach(body, key, fi, si, fu, su, fraction, z / height, bound, net)
}

fn chart_net(
    base: impl Fn(usize) -> Point,
    across: impl Fn(usize) -> Point,
    axis: usize,
    flip: bool,
    fu: bool,
    fraction: &Q,
    z: &Q,
) -> Vec<[Q; 4]> {
    let mut net = vec![];
    for [x, y, w] in section() {
        for j in 0..2 {
            let k = j ^ usize::from(flip);
            let a = base(k);
            let mut h = [&a[0] * q(w), &a[1] * q(w), &a[2] * q(w), q(w)];
            h[axis] += fraction * &across(k)[axis] * q(x);
            h[2] += z * q(if fu { y } else { -y });
            net.push(h);
        }
    }
    net
}
fn attach(
    body: &NurbsBody,
    key: &[String; 3],
    fi: usize,
    si: usize,
    fu: bool,
    su: bool,
    fraction: Q,
    step_z: Q,
    bound: Q,
    net: Vec<[Q; 4]>,
) -> Result<NurbsBody> {
    let f = &body.boundary_regions[fi];
    let full = [Ratio::zero(), Ratio::one()];
    let flip = fu != su;
    let id = format!("{}/inside-round/{}", key[1], key[2]);
    let knots = |n| [vec![full[0]; n], vec![full[1]; n]].concat();
    let v = NurbsVolume {
        id: id.clone(),
        degrees: [2, 2, 1],
        shape: [3, 3, 2],
        knots: [knots(3), knots(3), knots(2)],
        controls: crate::curved_skeleton::integral_controls(&net)
            .map_err(|_| "passage_overflow")?,
    };
    let rails = [
        [Some(true), Some(false), None],
        [Some(false), Some(true), None],
        [Some(true), Some(true), None],
    ];
    if jacobian3::verdict(v.degrees, &v.controls, &rails) != jacobian3::Verdict::Certified {
        return Err("passage_jacobian");
    }
    let mut out = body.clone();
    out.parents.push(v);
    let face = |axis, upper| BoundaryRegion {
        parent_id: id.clone(),
        axis,
        upper,
        domain: [full; 2],
    };
    for (index, dim, high, step, orientation) in [
        (
            fi,
            0,
            su,
            fraction,
            Orientation {
                swap: false,
                flip_first: su,
                flip_second: flip,
            },
        ),
        (
            si,
            1,
            !fu,
            step_z,
            Orientation {
                swap: true,
                flip_first: flip,
                flip_second: !fu,
            },
        ),
    ] {
        let rem = &mut out.boundary_regions[index].region;
        let mut part = rem.clone();
        let h = usize::from(high);
        let at = stored(&(rational(rem.domain[dim][h]) + if high { -step } else { step }))?;
        rem.domain[dim][h] = at;
        part.domain[dim][1 - h] = at;
        out.interfaces.push(VolumeInterface {
            first: part,
            second: face(1 - dim, false),
            orientation,
        });
    }
    for (axis, upper) in [(0, true), (1, true), (2, false), (2, true)] {
        let mut patch = f.clone();
        patch.region = face(axis, upper);
        if let Json::Object(fields) = &mut patch.lineage {
            fields.insert("role".into(), Json::String("passage_round".into()));
        }
        if let Json::Object(fields) = &mut patch.metadata {
            fields.insert(
                "normal_radius_error_bound_mm".into(),
                Json::String(bound.to_string()),
            );
        }
        out.boundary_regions.push(patch);
    }
    out.validate_structure()?;
    out.validate_interface_orientation()?;
    Ok(out)
}
