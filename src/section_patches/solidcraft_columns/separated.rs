//! Prefer a separating stock section. If explicitly enabled, try a
//! spatial pair when the independent sweeps cannot be separated.
use super::{construct::SpatialMethod, frame::child, *};
use crate::{
    constraint_system::Ratio,
    incidence::Orientation,
    nurbs_body::WideNurbsBody,
    nurbs_interface::{tangent_axes, BoundaryRegion, VolumeInterface},
    nurbs_volume::{rational, stored_ratio},
    section_patches::columns::placed_cells_wide,
};
use num_traits::Zero;
mod crossing;
mod layers;
pub(super) mod oblique;
const DIMS: [&str; 3] = ["length", "width", "height"];
type Bounds = [[Q; 2]; 3];

struct Extent {
    bounds: Bounds,
    direction: Option<usize>,
}
/// The incident stock faces define a sweep axis only when every active
/// tool reaches that boundary along one common coordinate. Resolve a
/// proper frame using the stock and tool extents, independent of picks.
/// The preferred X direction follows the longer section side and starts
/// from the nearer wall. Opposing entry faces have no preferred sign.
pub(super) fn box_basis(input: &Json) -> Option<([usize; 3], [bool; 3])> {
    // Determine incidence in the same integer unit as layout. A raw
    // translation alone must never reintroduce a physical coordinate grid.
    let (normalized, _) = units::normalize(input).ok()?;
    let commands = normalized
        .field("script")
        .unwrap_or(&normalized)
        .field("commands")
        .ok()?
        .items()
        .ok()?;
    let mut operands = Vec::new();
    for command in commands {
        let f = command.field("params").ok()?.field("feature").ok()?;
        if f.field("suppressed").and_then(Json::bool) == Ok(true) {
            continue;
        }
        let Extent {
            bounds,
            direction: None,
        } = extent(command).ok()?
        else {
            return None;
        };
        operands.push(bounds);
    }
    let (stock, tools) = operands.split_first()?;
    let mut normal = None;
    let (mut lower, mut upper) = (false, false);
    for bounds in tools {
        let mut incident = None;
        for (i, ([a, b], [lo, hi])) in bounds.iter().zip(stock).enumerate() {
            if b < lo || a > hi {
                return None;
            }
            if a <= lo || b >= hi {
                if incident.replace(i).is_some() {
                    return None;
                }
                lower |= a <= lo;
                upper |= b >= hi;
            }
        }
        let axis = incident?;
        if normal
            .replace(axis)
            .is_some_and(|previous| previous != axis)
        {
            return None;
        }
    }
    let z = normal?;
    let (u, v) = ((z + 1) % 3, (z + 2) % 3);
    let swap = operands
        .iter()
        .find_map(|p| {
            let a = &p[u][1] - &p[u][0];
            let b = &p[v][1] - &p[v][0];
            (a != b).then_some(a < b)
        })
        .unwrap_or(false);
    let (x, y) = if swap { (v, u) } else { (u, v) };
    let flip_z = lower && !upper;
    let flip_x = tools
        .iter()
        .find_map(|p| {
            let a = &p[x][0] - &stock[x][0];
            let b = &stock[x][1] - &p[x][1];
            (a != b).then_some(a > b)
        })
        .unwrap_or(false);
    Some(([x, y, z], [flip_x, swap ^ flip_x ^ flip_z, flip_z]))
}

fn extent(cmd: &Json) -> Result<Extent> {
    if cmd.field("command")?.text()? != "timeline.add" {
        return Err("expected timeline command");
    }
    let f = cmd.field("params")?.field("feature")?;
    let height = raw_literal(f.field("height")?)?;
    match f.field("type")?.text()? {
        "box" => {
            let origin = xyz(f.field("corner")?)?;
            let dim = [
                raw_literal(f.field("length")?)?,
                raw_literal(f.field("width")?)?,
                height,
            ];
            if dim.iter().any(|x| !x.is_positive()) {
                return Err("expected positive dimension");
            }
            Ok(Extent {
                bounds: [0, 1, 2].map(|i| [origin[i].clone(), &origin[i] + &dim[i]]),
                direction: None,
            })
        }
        "cylinder" => {
            let p = xyz(f.field("base")?)?;
            let a = axis_components(f.field("axis")?)?;
            let r = raw_literal(f.field("radius")?)?;
            let d = a
                .iter()
                .position(|v| v.abs().is_one())
                .ok_or("expected axial tool")?;
            if !r.is_positive() || a.iter().filter(|v| !v.is_zero()).count() != 1 {
                return Err("invalid axial tool");
            }
            let bounds = [0, 1, 2].map(|i| {
                if i != d {
                    return [&p[i] - &r, &p[i] + &r];
                }
                let mut ends = [p[i].clone(), &p[i] + &height * &a[i]];
                ends.sort();
                ends
            });
            Ok(Extent {
                bounds,
                direction: Some(d),
            })
        }
        _ => Err("separation requires box or cylinder tools"),
    }
}

fn separator(stock: &Bounds, tools: &[Extent]) -> Result<(usize, Q)> {
    let mut best: Option<(Q, usize, Q)> = None;
    for d in 0..3 {
        let mut order: Vec<_> = tools.iter().collect();
        order.sort_by_key(|s| &s.bounds[d][0]);
        let mut low = &stock[d][0];
        let single = |chunk: &[&Extent]| {
            chunk
                .iter()
                .filter_map(|s| s.direction)
                .collect::<BTreeSet<_>>()
                .len()
                == 1
        };
        for i in 1..order.len() {
            low = low.max(&order[i - 1].bounds[d][1]);
            let high = (&stock[d][1]).min(&order[i].bounds[d][0]);
            if high <= low || !single(&order[..i]) || !single(&order[i..]) {
                continue;
            }
            let gap = high - low;
            let at = (high + low) / Q::from_integer(2.into());
            if best.as_ref().is_none_or(|(g, _, _)| gap > *g) && decimals(&at).is_ok() {
                best = Some((gap, d, at))
            }
        }
    }
    best.map(|(_, d, at)| (d, at))
        .ok_or("no clear stock plane between tool axes, spatial intersection required")
}

fn subhistory(input: &Json, cmds: &[&Json], d: usize, lo: &Q, hi: &Q) -> Result<Json> {
    let mut history = input.clone();
    let mut block = cmds[0].clone();
    let f = child(child(&mut block, "params")?, "feature")?;
    // A preserved stock corner need not be representable on the
    // artificial section grid. Keep its original input spelling.
    if xyz(f.field("corner")?)?[d] != *lo {
        array(child(f, "corner")?)?[d] = decimals(lo)?;
    }
    *child(f, DIMS[d])? = decimals(&(hi - lo))?;
    let mut steps = vec![block];
    steps.extend(cmds[1..].iter().copied().cloned());
    let count = steps.len();
    let script = if history.field("script").is_ok() {
        child(&mut history, "script")?
    } else {
        &mut history
    };
    *child(script, "commands")? = Json::Array(steps);
    if history.field("steps").is_ok() {
        *child(&mut history, "steps")? = num(count)
    }
    Ok(history)
}

fn columns(history: &Json) -> Result<WideNurbsBody> {
    let (frame, local) = ColumnFrame::align(history)?;
    let (mut cell, contacts) =
        placed_cells_wide(&local, None).map_err(|_| "cannot certify separated subhistory")?;
    if cell.profile_bound_mm.is_some() {
        return Err("separated sweeps require exact profiles");
    }
    if !contacts.is_empty() {
        return Err("separated sweeps require undisplaced contacts");
    }
    frame.restore(&mut cell.body);
    Ok(cell.body)
}

fn half(
    input: &Json,
    cmds: &[&Json],
    tools: &[Extent],
    stock: &Bounds,
    d: usize,
    at: &Q,
    right: bool,
) -> Result<WideNurbsBody> {
    let mut selected = vec![cmds[0]];
    selected.extend(
        cmds[1..]
            .iter()
            .zip(tools)
            .filter_map(|(&cmd, t)| ((t.bounds[d][0] > *at) == right).then_some(cmd)),
    );
    let (lo, hi) = if right {
        (at, &stock[d][1])
    } else {
        (&stock[d][0], at)
    };
    let b = columns(&subhistory(input, &selected, d, lo, hi)?)?;
    for v in &b.parents {
        for h in &v.controls {
            let x = Q::new(h[d].into(), h[3].into());
            if x != *at && (x > *at) != right {
                return Err("parent exceeds separating half-space");
            }
        }
    }
    Ok(b)
}

/// None delegates a conventional history to the single-frame builder.
pub fn separated(input: &Json) -> Result<Option<WideNurbsBody>> {
    Ok(mixed(input, false, None)?.map(|c| c.body))
}

pub(super) fn mixed(
    input: &Json,
    allow_cross: bool,
    finish_limit: Option<&Q>,
) -> Result<Option<Spatial>> {
    if !matches!(ColumnFrame::align(input), Err(frame::MIXED)) {
        return Ok(None);
    }
    let all = input
        .field("script")
        .unwrap_or(input)
        .field("commands")?
        .items()?;
    if input
        .field("omitted")
        .is_ok_and(|v| !v.items().is_ok_and(|v| v.is_empty()))
        || input
            .field("steps")
            .is_ok_and(|v| v.number::<usize>() != Ok(all.len()))
    {
        return Err("incomplete separated history");
    }
    let mut commands = vec![];
    let mut ids = BTreeSet::new();
    let mut output = None;
    for cmd in all {
        let f = cmd.field("params")?.field("feature")?;
        if !ids.insert(f.field("id")?.number::<u64>()?) {
            return Err("repeated feature identity");
        }
        if f.field("suppressed")?.bool()? {
            continue;
        }
        if let Ok(names) = f.field("body_names") {
            let [name] = names.items()? else {
                return Err("ambiguous multi-frame output");
            };
            let name = name.text()?;
            if name.trim().is_empty() || output.replace(name).is_some_and(|prior| prior != name) {
                return Err("multi-frame operands must share a single body");
            }
        }
        if !commands.is_empty() && !matches!(f.field("operation")?.text()?, "join" | "cut") {
            return Err("expected one stock and local edits");
        }
        commands.push(cmd);
    }
    let stock = extent(commands.first().ok_or("missing stock")?)?;
    if stock.direction.is_some() {
        return Err("expected rectangular stock");
    }
    for c in &commands[1..] {
        if oblique::tilted(c)? {
            if !allow_cross {
                return Err("oblique axes require spatial construction");
            }
            return oblique::build(&stock.bounds, &commands).map(Some);
        }
    }
    let tools = commands[1..]
        .iter()
        .map(|cmd| extent(cmd))
        .collect::<Result<Vec<_>>>()?;
    let (axis, at) = match separator(&stock.bounds, &tools) {
        Ok(pair) => pair,
        Err(_) if allow_cross => {
            return crossing::build(&stock.bounds, &commands, &tools, finish_limit)
                .or_else(|why| {
                    if finish_limit.is_some() {
                        return Err(why);
                    }
                    layers::build(input, &stock.bounds, &commands, &tools).unwrap_or(Err(why))
                })
                .map(Some)
        }
        Err(e) => return Err(e),
    };
    let build = |side| half(input, &commands, &tools, &stock.bounds, axis, &at, side);
    let mut a = build(false)?;
    attach(&mut a, build(true)?, axis, &at, "adjacent/")?;
    Ok(Some(Spatial {
        body: a,
        method: SpatialMethod::Separated,
    }))
}

fn attach(
    a: &mut WideNurbsBody,
    mut b: WideNurbsBody,
    axis: usize,
    at: &Q,
    tag: &str,
) -> Result<()> {
    let left = extract(a, axis, at)?;
    rename(&mut b, tag);
    let right = extract(&mut b, axis, at)?;
    a.parents.extend(b.parents);
    a.interfaces.extend(b.interfaces);
    a.boundary_regions.extend(b.boundary_regions);
    for x in &left {
        for y in &right {
            if let Some(link) = intersect(x, y)? {
                a.interfaces.push(link)
            }
        }
    }
    a.validate_structure()?;
    a.validate_interface_orientation()?;
    Ok(())
}

fn rename(b: &mut WideNurbsBody, tag: &str) {
    let prefix = |s: &mut String| s.insert_str(0, tag);
    for p in &mut b.parents {
        prefix(&mut p.id)
    }
    for link in &mut b.interfaces {
        prefix(&mut link.first.parent_id);
        prefix(&mut link.second.parent_id);
    }
    for w in &mut b.boundary_regions {
        prefix(&mut w.region.parent_id)
    }
}

struct Tile {
    region: BoundaryRegion,
    axis: [usize; 2],
    limits: [[Q; 2]; 2],
}
fn extract(body: &mut WideNurbsBody, axis: usize, at: &Q) -> Result<Vec<Tile>> {
    if !body.embedded_edges.is_empty() {
        return Err("unexpected embedded edges in section");
    }
    let mut tiles = vec![];
    for w in std::mem::take(&mut body.boundary_regions) {
        let r = &w.region;
        let p = body.parent(&r.parent_id)?;
        let stride = p.shape[r.axis + 1..].iter().product::<usize>();
        let end = if r.upper { p.shape[r.axis] - 1 } else { 0 };
        if !p.controls.iter().enumerate().all(|(i, h)| {
            (i / stride) % p.shape[r.axis] != end || Q::new(h[axis].into(), h[3].into()) == *at
        }) {
            body.boundary_regions.push(w);
            continue;
        }
        let uv = tangent_axes(r.axis);
        let point = |u: usize, v: usize| {
            let mut t = [if r.upper { Ratio::one() } else { Ratio::zero() }; 3];
            t[uv[0]] = r.domain[0][u];
            t[uv[1]] = r.domain[1][v];
            p.evaluate(t)
                .map(|p| p.point)
                .map_err(|_| "invalid stock trace")
        };
        let o = point(0, 0)?;
        let ends = [point(1, 0)?, point(0, 1)?];
        let mut dims = [0; 2];
        for i in 0..2 {
            let diff: Vec<_> = (0..3).filter(|&j| o[j] != ends[i][j]).collect();
            if diff.len() != 1 || diff[0] == axis {
                return Err("non-rectangular mating region");
            }
            dims[i] = diff[0];
        }
        let last = point(1, 1)?;
        if dims[0] == dims[1] || (0..2).any(|i| last[dims[i]] != ends[i][dims[i]]) {
            return Err("skew mating region");
        }
        tiles.push(Tile {
            region: r.clone(),
            axis: dims,
            limits: [0, 1].map(|i| [o[dims[i]].clone(), ends[i][dims[i]].clone()]),
        });
    }
    if tiles.is_empty() {
        return Err("no exposed stock section");
    }
    Ok(tiles)
}

impl Tile {
    fn restrict(&self, i: usize, lo: &Q, hi: &Q) -> Result<[Ratio; 2]> {
        let [a, b] = &self.limits[i];
        let [start, end] = self.region.domain[i].map(rational);
        let t = |x: &Q| {
            stored_ratio(&start + (&end - &start) * (x - a) / (b - a))
                .map_err(|_| "unrepresentable stock trace restriction")
        };
        let mut v = [t(lo)?, t(hi)?];
        if b < a {
            v.swap(0, 1)
        }
        Ok(v)
    }
}
// The corners propose an affine clock. The exact rational trace comparison
// and complete tiling audit on the combined body certify every restriction.
fn intersect(a: &Tile, b: &Tile) -> Result<Option<VolumeInterface>> {
    let mut first = a.region.clone();
    let mut second = b.region.clone();
    let swap = a.axis[0] != b.axis[0];
    let mut flip = [false; 2];
    for i in 0..2 {
        let j = if swap { 1 - i } else { i };
        let [u, v] = &a.limits[i];
        let [s, t] = &b.limits[j];
        let lo = u.min(v).max(s.min(t));
        let hi = u.max(v).min(s.max(t));
        if hi <= lo {
            return Ok(None);
        }
        first.domain[i] = a.restrict(i, lo, hi)?;
        second.domain[j] = b.restrict(j, lo, hi)?;
        flip[i] = (u > v) != (s > t);
    }
    Ok(Some(VolumeInterface {
        first,
        second,
        orientation: Orientation {
            swap,
            flip_first: flip[0],
            flip_second: flip[1],
        },
    }))
}
