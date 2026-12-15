//! Recover an uncut band from an untreated perforated extrusion. The
//! separator is strictly behind the new floor and ahead of all original
//! cut control hulls. Its two sides therefore cover a full rectangle.
use super::*;
type P = [Q; 3];
type Arc = (String, Vec<P>);

// Refine only ambiguous hulls. Positive weights make each lower bound
// conservative. A point on or behind the requested plane disproves
// strict axial separation, but does not by itself prove intersection.
const MAX_CLEARANCE_BISECTIONS: usize = 12;
fn clearance_bound(net: &[P], k: usize, origin: &Q, n: &Q, depth: &Q, budget: usize) -> Result<Q> {
    let distance = |h: &P| (origin - &h[k] / &h[2]) * n;
    let low = net
        .iter()
        .map(distance)
        .min()
        .ok_or("lateral_section_empty")?;
    if &low > depth {
        return Ok(low);
    }
    if budget == 0 || &distance(&net[0]) <= depth || &distance(net.last().unwrap()) <= depth {
        return Err("lateral_section_no_certified_separator");
    }
    let (l, r) = crate::exact::bezier::split(net, &Q::new(1.into(), 2.into()));
    Ok(
        clearance_bound(&l, k, origin, n, depth, budget - 1)?.min(clearance_bound(
            &r,
            k,
            origin,
            n,
            depth,
            budget - 1,
        )?),
    )
}

pub(super) fn stock_split(
    section: &SectionHistory,
    entry: &str,
    frame: &PocketFrame,
    depth: &Q,
) -> Result<(NurbsBody, NurbsBody, Bounds, Q)> {
    let mut recipe = section.recipe()?;
    let Json::Object(ref mut fields) = recipe else {
        return Err("lateral_section_recipe");
    };
    let ops = fields
        .insert("operations".into(), Json::Array(vec![]))
        .ok_or("lateral_section_operations")?;
    if ops.items()?.is_empty() {
        return Err("lateral_section_empty");
    }
    let stock = local(&SectionHistory::new(recipe.clone())?.body()?, frame)?;
    let bounds = box_bounds(&stock, entry)?;
    let k = (0..2)
        .find(|&k| frame.normal[k].abs() == Q::one())
        .ok_or("lateral_section_axis")?;
    let n = &frame.normal[k];
    let mut clearance = &bounds[2][1] - &bounds[2][0];
    for op in ops.items()? {
        if op.field("operation")?.text()? != "remove" {
            return Err("lateral_section_requires_subtraction");
        }
        for x in profile_bounds(op, k)? {
            clearance = clearance.min((&frame.origin[k] - x) * n);
        }
    }
    if &clearance <= depth {
        let sketch = crate::curved_skeleton::parse_section(&section.recipe()?)?;
        clearance = &bounds[2][1] - &bounds[2][0];
        if &clearance <= depth {
            return Err("lateral_section_no_certified_separator");
        }
        for op in sketch.operations {
            for span in op.contour.spans {
                clearance = clearance.min(clearance_bound(
                    &span.controls,
                    k,
                    &frame.origin[k],
                    n,
                    depth,
                    MAX_CLEARANCE_BISECTIONS,
                )?);
            }
        }
    }
    let gap = crate::exact::simplest_rational_between(depth, &clearance)
        .filter(|t| t > depth && t < &clearance && decimals(t).is_ok())
        .unwrap_or_else(|| (depth + &clearance) / Q::from_integer(2.into()));
    let wall = &frame.origin[k] - n * &gap;
    let Json::Object(ref mut f) = recipe else {
        unreachable!()
    };
    f.insert("operations".into(), ops);
    let Some(Json::Object(o)) = f.get_mut("outer") else {
        return Err("lateral_section_outline");
    };
    let Some(Json::Array(lines)) = o.get_mut("nurbs_entities") else {
        return Err("lateral_section_lines");
    };
    for line in lines {
        let Json::Object(fields) = line else {
            return Err("lateral_section_line");
        };
        let Some(Json::Array(points)) = fields.get_mut("controls") else {
            return Err("lateral_section_points");
        };
        if points.len() != 2 {
            return Err("lateral_section_straight_sides_required");
        }
        let mut net = vec![];
        for p in points.iter() {
            let a = p.items()?;
            if a.len() != 3 {
                return Err("transverse_profile_control_shape");
            }
            let w = a[2].number::<i64>()?;
            if w <= 0 {
                return Err("transverse_profile_weight_nonpositive");
            }
            let mut h = [
                Q::new(a[0].number::<i64>()?.into(), w.into()),
                Q::new(a[1].number::<i64>()?.into(), w.into()),
                Q::zero(),
                Q::one(),
            ];
            if h[k] == frame.origin[k] {
                h[k] = wall.clone()
            }
            net.push(h);
        }
        *points = crate::exact::vector::encode_homogeneous_q(&net)?
            .into_iter()
            .map(|h| {
                Json::Array(
                    [h[0], h[1], h[3]]
                        .map(|x| Json::Number(x.to_string()))
                        .to_vec(),
                )
            })
            .collect();
    }
    crate::curved_skeleton::certify_separate_cut_loops(&recipe)?;
    let rest = local(&SectionHistory::new(recipe)?.body()?, frame)?;
    Ok((stock, rest, bounds, -gap))
}

// Give the run opposite the low vertex two intermediate corner jets.
// Splits use de Casteljau on the input controls, never a curve fit.
// The chosen six-sided chart is only a candidate. Every cell must pass
// exact map classification, including the two cells beneath the floor.
fn arcs(profile: &Json) -> Result<Vec<Arc>> {
    let mut arcs = vec![];
    for row in profile.field("nurbs_entities")?.items()? {
        let mut net = vec![];
        for p in row.field("controls")?.items()? {
            let a = p.items()?;
            if a.len() != 3 {
                return Err("transverse_profile_control_shape");
            }
            let w = a[2].number::<i64>()?;
            if w != row.field("controls")?.items()?[0].items()?[2].number::<i64>()? {
                return Err("lateral_section_polynomial_required");
            }
            net.push([
                Q::new(a[0].number::<i64>()?.into(), w.into()),
                Q::new(a[1].number::<i64>()?.into(), w.into()),
                Q::one(),
            ]);
        }
        arcs.push((row.field("id")?.text()?.to_string(), net));
    }

    if arcs.len() != 3 {
        return Err("lateral_section_three_spline_spans_required");
    }
    let area = (0..3)
        .map(|i| {
            let a = &arcs[i].1[0];
            let b = &arcs[(i + 1) % 3].1[0];
            &a[0] * &b[1] - &a[1] * &b[0]
        })
        .sum::<Q>();
    if area.is_negative() {
        arcs.reverse();
        for a in &mut arcs {
            a.1.reverse()
        }
    }
    let first = (0..3).min_by_key(|&i| arcs[i].1[0][1].clone()).unwrap();
    arcs.rotate_left(first);
    let half = Q::new(1.into(), 2.into());
    let (b, r) = crate::exact::bezier::split(&arcs[0].1, &half);
    let (ur, rest) = crate::exact::bezier::split(&arcs[1].1, &Q::new(1.into(), 4.into()));
    let (t, ul) = crate::exact::bezier::split(&rest, &Q::new(2.into(), 3.into()));
    let a = |i: usize, v| (arcs[i].0.clone(), v);
    Ok(vec![
        a(0, b),
        a(0, r),
        a(1, ur),
        a(1, t),
        a(1, ul),
        arcs[2].clone(),
    ])
}
// The front net follows the exact profile, with straight spokes out
// to the stock. Loft the floor net to a Cartesian grid on the separator.
// Neighboring faces use the same oriented arcs, including split spans.
fn warp(p: &NurbsVolume, grid: &Bounds, arcs: &[Arc]) -> Result<NurbsVolume> {
    let mid = (&grid[1][0] + &grid[1][1]) / Q::from_integer(2.into());
    let corners = [[0, 0], [1, 0], [1, 2], [1, 1], [0, 1], [0, 2]];
    let edge = |a: usize, b: usize| -> Vec<P> {
        let at = |i: usize| [coord(&p.controls[i], 0), coord(&p.controls[i], 1), Q::one()];
        let idx = |x: &P| {
            corners.iter().position(|ij| {
                x[0] == grid[0][ij[0]]
                    && x[1]
                        == if ij[1] == 2 {
                            mid.clone()
                        } else {
                            grid[1][ij[1]].clone()
                        }
            })
        };
        let mut points = [at(a), at(b)];
        let ids = points.each_ref().map(idx);
        if let [Some(i), Some(j)] = ids {
            if j == (i + 1) % 6 {
                return arcs[i].1.clone();
            }
            if i == (j + 1) % 6 {
                return arcs[j].1.iter().rev().cloned().collect();
            }
        }
        for (point, i) in points.iter_mut().zip(ids) {
            if let Some(i) = i {
                *point = arcs[i].1[0].clone()
            }
        }
        points.to_vec()
    };
    let (u, v, net) =
        crate::curved_skeleton::coons([edge(0, 4), edge(2, 6)], [edge(0, 2), edge(4, 6)])?;
    let mut controls = vec![];
    for (m, point) in net.iter().enumerate() {
        for z in [coord(&p.controls[0], 2), coord(&p.controls[1], 2)] {
            let mut h = [point[0].clone(), point[1].clone(), z.clone(), Q::one()];
            if z == grid[2][0] {
                for (k, i, d) in [(0, m / (v + 1), u), (1, m % (v + 1), v)] {
                    let lo = coord(&p.controls[0], k);
                    h[k] = &lo + (coord(&p.controls[6], k) - &lo) * Q::new(i.into(), d.into());
                }
            }
            controls.push(h);
        }
    }
    let out = NurbsVolume::from_bezier(&crate::bracket::BracketBlock {
        id: p.id.clone(),
        degrees: [u, v, 1],
        controls: crate::exact::vector::encode_homogeneous_q(&controls)?,
    })
    .map_err(|_| "lateral_section_net")?;
    for c in out.extract_bezier().map_err(|_| "lateral_section_span")? {
        c.map_class()?;
    }
    Ok(out)
}

pub(super) fn cut<const TANGENT: bool, const BALANCED: bool>(
    section: &SectionHistory,
    entry: &str,
    frame: &PocketFrame,
    depth: &Q,
    profile: &Json,
) -> Result<NurbsBody> {
    let (stock, rest, bounds, split) = match stock_split(section, entry, frame, depth) {
        Err("lateral_section_no_certified_separator") => {
            return super::synchronized::cut::<TANGENT, BALANCED>(
                section, entry, frame, depth, profile, None,
            )
        }
        other => other?,
    };
    lower(&stock, rest, &bounds, &split, frame, depth, profile)
}
fn lower(
    stock: &NurbsBody,
    mut rest: NurbsBody,
    bounds: &Bounds,
    split: &Q,
    frame: &PocketFrame,
    depth: &Q,
    profile: &Json,
) -> Result<NurbsBody> {
    let mut front = bounds.clone();
    front[2][0] = split.clone();
    let id = profile.field("id")?.text()?;
    // Check planar nesting against the original depth. The artificial
    // separator is rational and need not lie on the input decimal grid.
    checked_recipe(bounds, id, depth, profile)?;
    let grid = [
        profile_bounds(profile, 0)?,
        profile_bounds(profile, 1)?,
        front[2].clone(),
    ];
    if cartesian::rectangle(profile, &[grid[0].clone(), grid[1].clone()]).is_ok() {
        let mut slab = cartesian::slab(&front, id, depth, profile)?;
        join::assemble_slabs(&mut slab, &mut rest, stock, 2, split, bounds)?;
        world(&mut rest, frame)?;
        return Ok(rest);
    }
    let box_profile = rows(&grid, id)?;
    let mid = (&grid[1][0] + &grid[1][1]) / Q::from_integer(2.into());
    let mut slab = cartesian::tiled(&front, id, depth, &box_profile, Some(mid.clone()))?;
    let arcs = arcs(profile)?;
    for r in &mut slab.boundary_regions {
        if r.lineage.field("role").and_then(Json::text) == Ok("pocket_wall") {
            let side = r
                .lineage
                .field("sketch_entity_id")?
                .text()?
                .rsplit('/')
                .next()
                .unwrap()
                .parse::<usize>()
                .map_err(|_| "lateral_section_identity")?;
            let p = slab
                .parents
                .iter()
                .find(|p| p.id == r.region.parent_id)
                .unwrap();
            let upper = coord(&p.controls[0], 1) >= mid;
            let side = match side {
                0 => 0,
                1 => {
                    if upper {
                        2
                    } else {
                        1
                    }
                }
                2 => 3,
                _ => {
                    if upper {
                        4
                    } else {
                        5
                    }
                }
            };
            if let Json::Object(f) = &mut r.lineage {
                f.insert(
                    "sketch_entity_id".into(),
                    Json::String(arcs[side].0.clone()),
                );
            }
        }
    }
    for p in &mut slab.parents {
        *p = warp(p, &grid, &arcs)?;
    }
    join::assemble_slabs(&mut slab, &mut rest, stock, 2, split, bounds)?;
    world(&mut rest, frame)?;
    Ok(rest)
}

// A second treatment must never replay a fresh stock and drop the first.
pub(in crate::section_patches) fn opposite_cap(
    state: &NurbsBody,
    section: &SectionHistory,
    p: &crate::section_patches::TransverseProfileRequest,
    upper: bool,
    b: &Q,
    apply: impl FnOnce(&NurbsBody) -> Result<NurbsBody>,
) -> Result<NurbsBody> {
    if p.frame.y_axis[2] != Q::one() || !section.steps().is_empty() || !section.caps().is_empty() {
        return Err("native_cap_no_plain_span");
    }
    match stock_split(section, &p.entry_face_identity, &p.frame, &p.depth) {
        Err("lateral_section_no_certified_separator") => {
            super::end_band::edit(state, upper, b, apply)
        }
        _ => Err("native_cap_no_plain_span"),
    }
}

// A horizontal cap needs upright parents. Rebuild only the clear band
// as straight extrusions, then reconnect after the cap operation.
pub(in crate::section_patches) fn cap(
    state: &NurbsBody,
    section: &SectionHistory,
    p: &crate::section_patches::TransverseProfileRequest,
    upper: bool,
    b: &Q,
    apply: impl FnOnce(&NurbsBody) -> Result<NurbsBody>,
) -> Result<NurbsBody> {
    let frame = &p.frame;
    if frame.y_axis[2] != Q::one() || !section.steps().is_empty() || !section.caps().is_empty() {
        return Err("native_cap_no_plain_span");
    }
    let (stock, rear, bounds, split) =
        match stock_split(section, &p.entry_face_identity, frame, &p.depth) {
            Err("lateral_section_no_certified_separator") => {
                return super::end_band::edit(state, upper, b, apply)
            }
            result => result?,
        };
    let sketch = crate::curved_skeleton::parse_section(&section.recipe()?)?;
    if sketch
        .operations
        .iter()
        .any(|op| op.z[0] != Q::zero() || op.z[1] != sketch.height)
    {
        return Err("native_cap_requires_through_section");
    }
    let end = usize::from(upper);
    let edge = &bounds[1][end];
    let limit = &profile_bounds(&p.profile, 1)?[end];
    let room = (edge - limit).abs();
    if &room <= b {
        return Err("native_cap_lateral_clearance");
    }
    let width = (b + b).min((&room + b) / Q::from_integer(2.into()));
    let seam = if upper { edge - &width } else { edge + &width };
    let mut top = bounds.clone();
    let mut bottom = bounds.clone();
    top[1][1 - end] = seam.clone();
    bottom[1][end] = seam.clone();
    let mut band = retained_slab(&rear, &bounds, &top, 1)?;
    let mut front = top.clone();
    front[2][0] = split.clone();
    let mut block = retained_slab(
        &retained_slab(&stock, &bounds, &top, 1)?,
        &bounds,
        &front,
        2,
    )?;
    prefix(&mut block, "front/");
    let box_id = block.parents[0].id.clone();
    join::assemble_slabs(&mut block, &mut band, &stock, 2, &split, &bounds)?;
    // Give the shared stock side the same interpolation nodes on both sides.
    let front = band
        .parents
        .iter_mut()
        .find(|p| p.id == box_id)
        .ok_or("missing_cap_front")?;
    let mut breaks = vec![];
    for link in &band.interfaces {
        if link.first.parent_id != box_id {
            continue;
        }
        let axis = axes(link.first.axis)[0];
        for t in link.first.domain[0] {
            if t != crate::constraint_system::Ratio::zero()
                && t != crate::constraint_system::Ratio::one()
                && !breaks.contains(&(axis, t))
            {
                breaks.push((axis, t));
            }
        }
    }
    for (axis, t) in breaks {
        *front = front
            .insert_knot(axis, t, 1)
            .map_err(|_| "cap_front_knot")?;
    }
    world(&mut band, frame)?;
    let mut edited = apply(&band)?;
    let mut base = lower(
        &stock,
        retained_slab(&rear, &bounds, &bottom, 1)?,
        &bottom,
        &split,
        frame,
        &p.depth,
        &p.profile,
    )?;
    join::stack(&mut base, &mut edited, &rear, &(&seam + &frame.origin[2]))?;
    Ok(base)
}
pub(super) fn prefix(body: &mut NurbsBody, name: &str) {
    for p in &mut body.parents {
        p.id.insert_str(0, name);
    }
    for i in &mut body.interfaces {
        for region in [&mut i.first, &mut i.second] {
            region.parent_id.insert_str(0, name);
        }
    }
    for r in &mut body.boundary_regions {
        r.region.parent_id.insert_str(0, name);
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn seeded_clearance_against_quadratic_minimum() {
        let mut seed = 0x45193u64;
        let q = |x: i64| Q::from_integer(x.into());
        for i in 0..64 {
            seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1);
            let k = i % 2;
            let sign = q(if i % 4 < 2 { 1 } else { -1 });
            let origin = q((seed % 300) as i64 - 150);
            let scale = q(1 + (seed >> 32) as i64 % 31);
            // d(t) = scale * (2 + 4(t-1/2)^2), controls 3, 1, 3.
            let net = [3, 1, 3].map(|a| {
                let mut p = [Q::zero(), Q::zero(), Q::one()];
                p[k] = &origin - &sign * &scale * q(a);
                p
            });
            let bound =
                |d: &Q| clearance_bound(&net, k, &origin, &sign, d, MAX_CLEARANCE_BISECTIONS);
            assert_eq!(
                bound(&(&scale * Q::new(3.into(), 2.into()))).unwrap(),
                &scale * q(2)
            );
            assert!(bound(&(&scale * q(2))).is_err());
        }
    }
}
