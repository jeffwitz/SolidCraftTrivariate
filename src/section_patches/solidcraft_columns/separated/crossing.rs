//! Map perpendicular material removals into the common sweep frame.
//! The caller already ruled out an exact separating stock plane.
use super::*;
mod equal;
use crate::{
    curved_skeleton::{profile_loop, Loop},
    nurbs_volume::WideNurbsVolume,
    section_patches::transverse_profile::{blind_pair, sweep_pair},
    tolerance::{APPROX, COLUMN_RELATIVE},
};

fn mid(x: &[Q; 2]) -> Q {
    (&x[0] + &x[1]) / Q::from_integer(2.into())
}

pub(super) fn owner(command: &Json) -> Result<String> {
    let f = command.field("params")?.field("feature")?;
    Ok(format!("feature-{}", f.field("id")?.number::<u64>()?))
}

// A blind cut has one entry and one floor inside the stock.
// Return the physical floor and the sign of the outward entry normal.
struct Entry {
    floor: Q,
    upper: bool,
}
fn check(stock: &Bounds, command: &Json, tool: &Extent, block: &Json) -> Result<Option<Entry>> {
    let dir = tool.direction.ok_or("expected an axial sweep")?;
    let f = command.field("params")?.field("feature")?;
    if f.field("operation")?.text()? != "cut" {
        return Err("expected material removal");
    }
    let mut entry = None;
    for (i, [a, b]) in tool.bounds.iter().enumerate() {
        let [lo, hi] = &stock[i];
        if i == dir {
            entry = match (a <= lo, b >= hi) {
                (true, true) => None,
                (false, true) if a < hi => Some(Entry {
                    floor: a.clone(),
                    upper: true,
                }),
                (true, false) if b > lo => Some(Entry {
                    floor: b.clone(),
                    upper: false,
                }),
                _ => return Err("a crossing tool must enter through an end plane"),
            };
        } else if a <= lo || b >= hi {
            return Err("crossing touches an exterior stock edge");
        }
    }
    // Reuse the normal command and feature validator for each operand.
    let pair = object([(
        "commands",
        Json::Array(vec![block.clone(), command.clone()]),
    )]);
    let (_, source) = ColumnFrame::align(&pair)?;
    ordered(&source).map_err(|_| "invalid sweep operand")?;
    Ok(entry)
}

struct Frame {
    axes: [usize; 3],
    signs: [i32; 3],
    center: [Q; 3],
    scale: Q,
}
impl Frame {
    fn normalized(
        axes: [usize; 3],
        signs: [i32; 3],
        center: [Q; 3],
        smallest_radius: Q,
        finish_limit: Option<&Q>,
    ) -> (Self, Q) {
        let relative = Q::new(
            COLUMN_RELATIVE.numerator.into(),
            COLUMN_RELATIVE.denominator.into(),
        );
        let limit = Q::new(APPROX.numerator.into(), APPROX.denominator.into());
        let mut bound = (smallest_radius * relative).min(limit.clone());
        if let Some(cap) = finish_limit {
            bound = bound.min(cap / Q::from_integer(2.into()));
        }
        // A nonintegral unit can move an exact tool extremum off the
        // source lattice before a contact is resolved. Keep every input
        // multiple of the host quantum on the lattice. Rounding scale
        // upwards can only decrease the physical enclosure.
        let mut scale = limit / &bound;
        if finish_limit.is_some() {
            scale = scale.ceil();
        }
        let frame = Frame {
            axes,
            signs,
            center,
            scale,
        };
        (frame, bound)
    }
    fn bounds(&self, stock: &Bounds) -> Bounds {
        [0, 1, 2].map(|i| {
            let mut range = stock[self.axes[i]].each_ref().map(|x| self.local(i, x));
            range.sort();
            range
        })
    }
    fn local(&self, i: usize, x: &Q) -> Q {
        (x - &self.center[i]) * &self.scale * Q::from_integer(self.signs[i].into())
    }
    fn profile(&self, command: &Json, tool: &Extent) -> Result<(Loop, String)> {
        let id = owner(command)?;
        let ordinate = if tool.direction == Some(self.axes[1]) {
            2
        } else {
            1
        };
        let [x, y] = [0, ordinate].map(|i| self.local(i, &mid(&tool.bounds[self.axes[i]])));
        let radius = (&x - self.local(0, &tool.bounds[self.axes[0]][0])).abs();
        let contour = object([
            ("id", string(format!("{id}/loop-0"))),
            ("nurbs_entities", circle([x, y], radius, &id)?),
        ]);
        Ok((profile_loop(&contour)?, id))
    }
    fn restore(&self, v: crate::nurbs_volume::NurbsVolume) -> Result<WideNurbsVolume> {
        let net = v
            .controls
            .iter()
            .map(|h| {
                let mut out = h.map(|n| Q::from_integer(n.into()));
                for i in 0..3 {
                    out[self.axes[i]] = Q::from_integer(h[i].into())
                        * Q::from_integer(self.signs[i].into())
                        / &self.scale
                        + &self.center[i] * &out[3];
                }
                out
            })
            .collect::<Vec<_>>();
        WideNurbsVolume::from_exact(v.id, v.degrees, v.knots, v.shape, &net)
            .map_err(|_| "crossed sweep outside wide storage")
    }
}

pub(super) fn build(
    stock: &Bounds,
    commands: &[&Json],
    tools: &[Extent],
    finish_limit: Option<&Q>,
) -> Result<Spatial> {
    let ([block, first, second], [a, b]) = (commands, tools) else {
        return Err("need one isolated crossing pair");
    };
    let ea = check(stock, first, a, block)?;
    let eb = check(stock, second, b, block)?;
    let normal = (0..3)
        .find(|i| Some(*i) != a.direction && Some(*i) != b.direction)
        .ok_or("missing shared coordinate")?;
    let cyclic = a.direction == Some((normal + 1) % 3);
    if let (Some(one), Some(two)) = (&ea, &eb) {
        let tools = [(first, a, one), (second, b, two)];
        let [i, j] = if cyclic { [0, 1] } else { [1, 0] };
        let [(c, d, l), (e, f, h)] = [tools[i], tools[j]];
        let axes = [normal, (normal + 1) % 3, (normal + 2) % 3];
        let sign = |entry: &Entry| if entry.upper { 1 } else { -1 };
        let signs = [sign(l) * sign(h), sign(l), sign(h)];
        let center = [
            mid(&d.bounds[normal]),
            mid(&f.bounds[axes[1]]),
            mid(&d.bounds[axes[2]]),
        ];
        let radius = |v: &Extent| mid(&v.bounds[normal]) - &v.bounds[normal][0];
        let (frame, bound) =
            Frame::normalized(axes, signs, center, radius(d).min(radius(f)), finish_limit);
        let floor = [frame.local(1, &l.floor), frame.local(2, &h.floor)];
        let stock_id = owner(block)?;
        let local = frame.bounds(stock);
        let body = blind_pair(
            &local,
            &floor,
            finish_limit.is_some(),
            [frame.profile(c, d)?, frame.profile(e, f)?],
            &stock_id,
        )?;
        return lift(body, &frame, SpatialMethod::Synchronized { bound });
    }
    let ((c, d), (e, f), entry) = match (ea, eb) {
        (None, None) if !cyclic => ((second, b), (first, a), None),
        (None, other) => ((first, a), (second, b), other),
        (some, None) => ((second, b), (first, a), some),
        _ => unreachable!(),
    };
    let axes = [
        normal,
        d.direction.ok_or("missing through axis")?,
        f.direction.ok_or("missing second axis")?,
    ];
    let radius = |t: &Extent| mid(&t.bounds[normal]) - &t.bounds[normal][0];
    let stock_id = owner(block)?;
    let center = [
        mid(&d.bounds[normal]),
        mid(&f.bounds[axes[1]]),
        mid(&d.bounds[axes[2]]),
    ];
    if entry.is_none() && d.bounds[normal] == f.bounds[normal] {
        let ids = [owner(c)?, owner(e)?];
        let mut xyz = center.clone();
        for (i, v) in center.into_iter().enumerate() {
            xyz[axes[i]] = v;
        }
        return equal::exact(stock, xyz, radius(d), &stock_id, ids, [axes[1], axes[2]]);
    }
    if d.bounds[normal][0] == f.bounds[normal][1] || d.bounds[normal][1] == f.bounds[normal][0] {
        return Err("unresolved tangency of two projected extrema");
    }
    synchronized(
        stock,
        &stock_id,
        [(c, d), (e, f)],
        axes,
        center,
        entry,
        radius(d).min(radius(f)),
        finish_limit,
    )
}

fn synchronized(
    stock: &Bounds,
    stock_id: &str,
    profiles: [(&Json, &Extent); 2],
    axes: [usize; 3],
    center: [Q; 3],
    entry: Option<Entry>,
    smallest_radius: Q,
    finish_limit: Option<&Q>,
) -> Result<Spatial> {
    let [(through, t), (crossing, u)] = profiles;
    // Keep a direct frame. Reversing the entry normal also reverses
    // the projection unless the axis permutation is already odd.
    let sign = if entry.as_ref().is_some_and(|e| !e.upper) {
        -1
    } else {
        1
    };
    let signs = [
        if axes[1] == (axes[0] + 1) % 3 {
            sign
        } else {
            -sign
        },
        1,
        sign,
    ];
    let (frame, bound) = Frame::normalized(axes, signs, center, smallest_radius, finish_limit);
    let local = frame.bounds(stock);
    let floor = entry.map(|e| frame.local(2, &e.floor));
    let rear = frame.local(2, &t.bounds[axes[2]][usize::from(sign < 0)]);
    // A blind tool can stop wholly within a previous opening. Certify
    // containment of its entire end disk even with both profile errors.
    // Once hidden there is no end face to map or to load.
    let mut hidden = false;
    if let Some(h) = floor.as_ref().filter(|x| *x >= &rear) {
        let uncertainty = Q::new(APPROX.numerator.into(), APPROX.denominator.into());
        let safe = rear.abs() - &uncertainty;
        let far = u.bounds[axes[0]]
            .iter()
            .map(|x| frame.local(0, x).abs())
            .max()
            .unwrap()
            + uncertainty;
        if !safe.is_positive() || &far * &far + h * h >= &safe * &safe {
            return Err("unresolved partial crossing between a blind floor and a through wall");
        }
        hidden = true;
    }
    let body = sweep_pair(
        &local,
        floor.as_ref(),
        hidden,
        finish_limit.is_some(),
        [frame.profile(through, t)?, frame.profile(crossing, u)?],
        |r, k, upper| {
            let side = if upper == (signs[k] > 0) { "+" } else { "-" };
            r.feature = format!("feature/{stock_id}/{side}{}", axes[k]);
            r.lineage = object([
                ("operation_id", string(stock_id)),
                ("role", string("stock")),
            ]);
            Ok(())
        },
    )?;
    lift(body, &frame, SpatialMethod::Synchronized { bound })
}

fn lift(
    body: crate::nurbs_body::NurbsBody,
    frame: &Frame,
    method: SpatialMethod,
) -> Result<Spatial> {
    let body = WideNurbsBody {
        parents: body
            .parents
            .into_iter()
            .map(|p| frame.restore(p))
            .collect::<Result<_>>()?,
        interfaces: body.interfaces,
        boundary_regions: body.boundary_regions,
        embedded_edges: body.embedded_edges,
    };
    body.validate_structure()?;
    body.validate_interface_orientation()?;
    Ok(Spatial { body, method })
}
