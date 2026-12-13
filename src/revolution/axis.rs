//! Replace the innermost strip with a tiled disk. Each sector has two
//! straight radii and two halves of the same circular trace as the sleeve.
use super::*;
use crate::{
    bracket::BracketBlock,
    exact::bezier::{multiply_linear, split},
    nurbs_body::DesignBoundaryRegion as Face,
};

use crate::nurbs_body::geometry::{contains, pieces};
use std::collections::BTreeMap;

struct Strip {
    region: BoundaryRegion,
    ends: [Q; 2],
    reversed: bool,
    index: usize,
}

#[derive(Default)]
pub(super) struct Core {
    strips: Vec<Strip>,
    caps: BTreeMap<Q, Face>,
    radius: Q,
}

impl Core {
    // Read section boundary spans before moving any controls. The axis
    // disappears from the physical boundary. Only transverse radial ends
    // may shorten. Adjacent spans can belong to different design parents.
    fn collect(
        &mut self,
        base: &NurbsBody,
        p: &NurbsVolume,
        axis: usize,
        offset: &Q,
        side: &Q,
    ) -> Result<()> {
        if p.degrees != [1, 1, 1] || p.controls.iter().any(|h| h[3] != p.controls[0][3]) {
            return Err("revolution_axis_requires_linear_strip");
        }
        for f in pieces(p)? {
            let region = f.region;
            if region.axis == 2 {
                continue;
            }
            let Some(design) = base
                .boundary_regions
                .iter()
                .find(|b| contains(&b.region, &region))
            else {
                continue;
            };
            let [a, b, _, _] = f.corners;
            let on = [a[1 - axis] == *offset, b[1 - axis] == *offset];
            match on {
                [false, false] => continue,
                [true, true] => {
                    let mut ends = [a[axis].clone(), b[axis].clone()];
                    let forward = (axis == 0) == side.is_positive();
                    let reversed = (ends[0] < ends[1]) != forward;
                    if reversed {
                        ends.swap(0, 1)
                    }
                    self.strips.push(Strip {
                        region,
                        ends,
                        reversed,
                        index: self.strips.len(),
                    });
                }
                _ => {
                    if a[axis] != b[axis]
                        || self.caps.insert(a[axis].clone(), design.clone()).is_some()
                    {
                        return Err("revolution_requires_radial_ends");
                    }
                }
            }
        }
        Ok(())
    }
}

pub(super) fn prepare(base: &mut NurbsBody, axis: usize, offset: &Q, side: &Q) -> Result<Core> {
    let r = 1 - axis;
    let distance = |h: &[i64; 4]| (n(h[r]) / n(h[3]) - offset).abs();
    let mut core = Core::default();
    let touches = |p: &NurbsVolume| p.controls.iter().any(|h| distance(h).is_zero());
    if !base.parents.iter().any(touches) {
        return Ok(core);
    }
    for p in base.parents.iter().filter(|p| touches(p)) {
        core.collect(base, p, axis, offset, side)?;
    }
    if core.strips.is_empty() {
        return Err("revolution_requires_full_axis_edge");
    }
    core.radius = base
        .parents
        .iter()
        .flat_map(|p| &p.controls)
        .map(distance)
        .filter(|x| !x.is_zero())
        .min()
        .ok_or("empty_revolution")?
        / n(2);
    for p in base.parents.iter_mut().filter(|p| touches(p)) {
        let net = p
            .controls
            .iter()
            .map(|h| {
                let mut out = h.map(n);
                if distance(h).is_zero() {
                    out[r] = (offset + side * &core.radius) * &out[3]
                }
                out
            })
            .collect::<Vec<_>>();
        p.controls = encode_homogeneous_q(&net)?;
        for cell in p.extract_bezier().map_err(|_| "invalid_revolution_strip")? {
            cell.map_class()?;
        }
    }
    base.validate_structure()?;
    Ok(core)
}

fn face(p: &NurbsVolume, a: usize, b: bool) -> Result<BoundaryRegion> {
    BoundaryRegion::whole(p, a, b).map_err(|_| "invalid_revolution_side")
}
fn disk(t: &Q) -> Result<Vec<[Q; 3]>> {
    let arc = [
        [n(1), n(0), n(1)],
        [n(1), t.clone(), n(1)],
        [n(1) - t * t, t + t, n(1) + t * t],
    ];
    let (right, mut top) = split(&arc, &(n(1) / n(2)));
    top.reverse();
    let origin = [n(0), n(0), n(1)];
    let bottom = multiply_linear(&[origin.clone(), arc[0].clone()], &n(1), &n(1))?;
    let end = arc[2].clone().map(|x| x / &arc[2][2]);
    let left = multiply_linear(&[origin.clone(), end], &n(1), &arc[2][2])?;
    let center = std::array::from_fn(|i| {
        (&left[1][i] + &right[1][i] + &bottom[1][i] + &top[1][i]) / n(2)
            - (&origin[i] + &arc[0][i] + &arc[2][i] + &right[2][i]) / n(4)
    });
    let net = vec![
        origin,
        left[1].clone(),
        left[2].clone(),
        bottom[1].clone(),
        center,
        top[1].clone(),
        right[0].clone(),
        right[1].clone(),
        right[2].clone(),
    ];
    if !crate::section_patches::jacobian::certify([2, 2], &net, Some([true, true])) {
        return Err("revolution_sector_uncertified");
    }
    Ok(net)
}

struct Frame<'a> {
    axis: usize,
    offset: &'a Q,
    side: &'a Q,
    radius: &'a Q,
}

impl Frame<'_> {
    fn volume(&self, s: &Strip, k: usize, net: &[[Q; 3]]) -> Result<NurbsVolume> {
        let mut controls = vec![];
        for h in net {
            let [mut x, mut y, w] = h.clone();
            for _ in 0..k {
                (x, y) = (-y, x)
            }
            for end in &s.ends {
                let mut a = [n(0), n(0), self.radius * &y, w.clone()];
                a[self.axis] = end * &w;
                a[1 - self.axis] = self.offset * &w + self.side * self.radius * &x;
                controls.push(a)
            }
        }
        NurbsVolume::from_bezier(&BracketBlock {
            id: id(s, k),
            degrees: [2, 2, 1],
            controls: encode_homogeneous_q(&controls)?,
        })
        .map_err(|_| "revolution_core_storage")
    }
}

fn id(s: &Strip, k: usize) -> String {
    format!("core/{k}/{}", s.index)
}
fn inherit(b: &mut NurbsBody, source: &Face, region: BoundaryRegion) {
    b.boundary_regions.push(Face {
        region,
        ..source.clone()
    })
}

fn join(
    b: &mut NurbsBody,
    first: BoundaryRegion,
    second: BoundaryRegion,
    swap: bool,
    flip_first: bool,
    flip_second: bool,
) {
    b.interfaces.push(VolumeInterface {
        first,
        second,
        orientation: Orientation {
            swap,
            flip_first,
            flip_second,
        },
    })
}

fn attach(body: &mut NurbsBody, p: &NurbsVolume, s: &Strip, k: usize) -> Result<()> {
    let mut sleeve = s.region.clone();
    sleeve.parent_id = format!("turn/{k}/{}", s.region.parent_id);
    body.boundary_regions
        .retain(|f| !contains(&f.region, &sleeve));
    let half = Ratio::new(1, 2)?;
    for a in 0..2 {
        let mut region = sleeve.clone();
        region.domain[1][1 - a] = half;
        join(body, face(p, a, true)?, region, true, a == 1, s.reversed);
    }
    Ok(())
}

fn source(base: &NurbsBody, s: &Strip, upper: bool) -> Result<Face> {
    base.boundary_regions
        .iter()
        .find(|f| {
            f.region.parent_id == s.region.parent_id
                && f.region.axis == 2
                && f.region.upper == upper
        })
        .cloned()
        .ok_or("missing_axis_sector_lineage")
}

// If a cap meets a sector through another sleeve parent, the split of
// the circular edge must be visible from that parent as well. Split only
// the incident interface records. No extra knot or volume is needed.
fn share_arc_breaks(body: &mut NurbsBody, strips: &[Strip], count: usize) -> Result<()> {
    let ids = (0..count)
        .flat_map(|k| {
            strips
                .iter()
                .map(move |s| format!("turn/{k}/{}", s.region.parent_id))
        })
        .collect::<std::collections::BTreeSet<_>>();
    let half = Ratio::new(1, 2)?;
    let mut additional = vec![];
    for i in &mut body.interfaces {
        if i.first.axis == 2
            || !(ids.contains(&i.first.parent_id) || ids.contains(&i.second.parent_id))
        {
            continue;
        }
        if i.orientation.swap || i.orientation.flip_second || i.second.axis == 2 {
            return Err("unexpected_sweep_interface");
        }
        let mut next = i.clone();
        i.first.domain[1][1] = half;
        i.second.domain[1][1] = half;
        next.first.domain[1][0] = half;
        next.second.domain[1][0] = half;
        additional.push(next);
    }
    body.interfaces.extend(additional);
    Ok(())
}

pub(super) fn fill(
    body: &mut NurbsBody,
    base: &NurbsBody,
    axis: usize,
    offset: &Q,
    side: &Q,
    turn: u16,
    last: &Q,
    prepared: Core,
) -> Result<()> {
    let Core {
        strips,
        radius,
        caps,
    } = prepared;
    if strips.is_empty() {
        return Ok(());
    }
    let frame = Frame {
        axis,
        offset,
        side,
        radius: &radius,
    };
    let count = usize::from(turn.div_ceil(90));
    share_arc_breaks(body, &strips, count)?;
    for k in 0..count {
        let end = k + 1 == count;
        let net = disk(&if end { last.clone() } else { Q::one() })?;
        for s in &strips {
            let p = frame.volume(s, k, &net)?;
            attach(body, &p, s, k)?;
            for upper in [false, true] {
                let a = usize::from(upper);
                let region = face(&p, 2, upper)?;
                if let Some(other) = strips.iter().find(|o| o.ends[1 - a] == s.ends[a]) {
                    if upper {
                        let mut next = region.clone();
                        next.parent_id = id(other, k);
                        next.upper = false;
                        join(body, region, next, false, false, false);
                    }
                } else {
                    inherit(
                        body,
                        caps.get(&s.ends[a]).ok_or("missing_axis_end_lineage")?,
                        region,
                    );
                }
            }
            if k == 0 && turn != 360 {
                inherit(body, &source(base, s, false)?, face(&p, 1, false)?)
            }
            if end && turn != 360 {
                inherit(body, &source(base, s, true)?, face(&p, 0, false)?)
            } else {
                let mut next = face(&p, 1, false)?;
                next.parent_id = id(s, (k + 1) % count);
                join(body, face(&p, 0, false)?, next, false, false, false)
            }
            body.parents.push(p);
        }
    }
    Ok(())
}
