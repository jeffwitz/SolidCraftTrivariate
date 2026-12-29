//! Orthogonal closed-profile cuts on a rectangular stock with a disjoint
//! circular pocket. Two rectangular slabs are partitioned by the existing
//! native operators and joined along their exact affine subface maps.
mod cartesian;
pub(super) mod crossing;
mod crossing_geometry;
mod end_band;
mod join;
mod neighbor;
pub(super) mod opening;
pub(super) mod perforated;
mod synchronized;
use super::{
    through_cut::{localize_pocket_volume, worldize_pocket_volume},
    NativeHistory, NativeOperation, PocketFrame, SectionHistory,
};
use crate::{
    exact::{bezier::Q, vector::dot3_q},
    json::{object, Json},
    nurbs_body::{DesignBoundaryRegion, NurbsBody},
    nurbs_volume::NurbsVolume,
};
use num_traits::{One, Signed, Zero};
pub use synchronized::mixed;
pub(super) use synchronized::{blind_pair, paired_stations, sweep_pair, Station};
type Result<T> = std::result::Result<T, &'static str>;
type Bounds = [[Q; 2]; 3];

fn axes(normal: usize) -> [usize; 2] {
    match normal {
        0 => [1, 2],
        1 => [0, 2],
        _ => [0, 1],
    }
}

fn limits(points: impl Iterator<Item = Q>) -> Result<[Q; 2]> {
    let mut points = points;
    let first = points.next().ok_or("transverse_profile_empty_bounds")?;
    Ok(points.fold([first.clone(), first], |[lo, hi], p| {
        [lo.min(p.clone()), hi.max(p)]
    }))
}
fn coord(h: &[i64; 4], axis: usize) -> Q {
    Q::new(h[axis].into(), h[3].into())
}
fn on_plane(p: &NurbsVolume, r: &DesignBoundaryRegion, k: usize, h: &Q) -> bool {
    let ax = r.region.axis;
    let tip = if r.region.upper { p.shape[ax] - 1 } else { 0 };
    if p.controls
        .iter()
        .enumerate()
        .filter(|(i, _)| {
            [
                i / (p.shape[1] * p.shape[2]),
                i / p.shape[2] % p.shape[1],
                i % p.shape[2],
            ][ax]
                == tip
        })
        .all(|(_, c)| coord(c, k) == *h)
    {
        return true;
    }
    let Ok(domain) = p.domain() else { return false };
    let tangents = axes(ax);
    if r.region.domain == tangents.map(|a| domain[a]) {
        return false;
    }
    let Ok(cells) = p.extract_bezier() else {
        return false;
    };
    let end = usize::from(r.region.upper);
    let mut found = false;
    for c in cells {
        if c.domain[ax][end] != domain[ax][end]
            || (0..2).any(|j| {
                let interval = c.domain[tangents[j]];
                interval[1].cmp_value(&r.region.domain[j][0]).is_le()
                    || interval[0].cmp_value(&r.region.domain[j][1]).is_ge()
            })
        {
            continue;
        }
        // A polynomial vanishing on an open subrectangle vanishes on the
        // entire intersected Bezier span. Testing the homogeneous plane
        // equation on its coefficients therefore handles partial bounds.
        let (_, controls) = crate::boundary_shell::extract(&c.block, ax, r.region.upper);
        if !controls.iter().all(|c| coord(c, k) == *h) {
            return false;
        }
        found = true;
    }
    found
}
fn local(body: &NurbsBody, frame: &PocketFrame) -> Result<NurbsBody> {
    let mut out = body.clone();
    for p in &mut out.parents {
        *p = localize_pocket_volume(p, frame)?
    }
    Ok(out)
}
fn world(body: &mut NurbsBody, frame: &PocketFrame) -> Result<()> {
    for p in &mut body.parents {
        *p = worldize_pocket_volume(p, frame)?
    }
    Ok(())
}
fn identity(r: &DesignBoundaryRegion) -> Result<String> {
    let l = &r.lineage;
    Ok(crate::edge_ops::request::design_face_name(
        l.field("operation_id")?.text()?,
        l.field("role")?.text()?,
        l.field("sketch_entity_id").and_then(Json::text).ok(),
    ))
}
fn box_bounds(stock: &NurbsBody, selected: &str) -> Result<Bounds> {
    let [p] = stock.parents.as_slice() else {
        return Err("transverse_profile_requires_rectangular_base");
    };
    if p.shape != [2; 3]
        || p.degrees != [1; 3]
        || !p.controls.iter().all(|h| h[3] == p.controls[0][3])
        || !stock.interfaces.is_empty()
        || !stock.embedded_edges.is_empty()
    {
        return Err("transverse_profile_requires_affine_base");
    }
    let bounds: Bounds = std::array::from_fn(|k| {
        limits(p.controls.iter().map(|h| coord(h, k))).expect("nonempty affine net")
    });
    for k in 0..3 {
        for j in 0..2 {
            let mut regions = stock
                .boundary_regions
                .iter()
                .filter(|r| on_plane(p, r, k, &bounds[k][j]));
            let r = regions
                .next()
                .ok_or("transverse_profile_requires_box_in_sketch_frame")?;
            if regions.next().is_some() {
                return Err("transverse_profile_ambiguous_box_face");
            }
            if k == 2 && j == 1 && (!bounds[k][j].is_zero() || identity(r)? != selected) {
                return Err("transverse_profile_entry_face_or_frame_mismatch");
            }
        }
    }
    Ok(bounds)
}
fn protected_bounds(
    current: &NurbsBody,
    k: usize,
    floor_feature: &str,
    disk: &[Q; 2],
) -> Result<[Q; 2]> {
    let mut coords = Vec::new();
    for r in &current.boundary_regions {
        let role = r.lineage.field("role")?.text()?;
        // The circular fill proves coverage of the disk. Its rational Coons
        // controls can be far outside it; a floor bevel only shrinks its radius.
        if role == "blind_floor" && r.feature == floor_feature {
            coords.extend(disk.iter().cloned());
            continue;
        }
        if matches!(role, "lateral" | "cap_start" | "cap_end") {
            continue;
        }
        let p = current.parent(&r.region.parent_id)?;
        let ax = r.region.axis;
        let t = axes(ax);
        let e = usize::from(r.region.upper);
        let end = p
            .domain()
            .map_err(|_| "transverse_profile_invalid_parent")?[ax][e];
        for cell in p
            .extract_bezier()
            .map_err(|_| "transverse_profile_extract_protected_faces")?
        {
            if cell.domain[ax][e] != end
                || (0..2).any(|j| {
                    let a = t[j];
                    cell.domain[a][1].cmp_value(&r.region.domain[j][0]).is_le()
                        || cell.domain[a][0].cmp_value(&r.region.domain[j][1]).is_ge()
                })
            {
                continue;
            }
            let (_, h) = crate::boundary_shell::extract(&cell.block, ax, r.region.upper);
            coords.extend(h.iter().map(|h| coord(h, k)));
        }
    }
    limits(coords.into_iter())
}
fn profile_bounds(profile: &Json, k: usize) -> Result<[Q; 2]> {
    let mut coords = Vec::new();
    for row in profile.field("nurbs_entities")?.items()? {
        for p in row.field("controls")?.items()? {
            let h = p.items()?;
            if h.len() != 3 {
                return Err("transverse_profile_control_shape");
            }
            let w = h[2].number::<i64>()?;
            if w <= 0 {
                return Err("transverse_profile_weight_nonpositive");
            }
            coords.push(Q::new(h[k].number::<i64>()?.into(), w.into()));
        }
    }
    limits(coords.into_iter())
}
pub(super) fn decimals(x: &Q) -> Result<Json> {
    let q = crate::tolerance::QUANTUM;
    let ticks = x * Q::new(q.denominator.into(), q.numerator.into());
    if !ticks.is_integer() {
        return Err("transverse_profile_stock_outside_sketch_grid");
    }
    let e = super::sketch_input::exponent(q.denominator)?;
    Ok(Json::Number(format!(
        "{}e-{e}",
        ticks.to_integer() * q.numerator
    )))
}
fn rows(rect: &Bounds, id: &str) -> Result<Json> {
    let mut curves = Vec::new();
    let corners = [[0, 0], [1, 0], [1, 1], [0, 1]];
    for i in 0..4 {
        let p = [corners[i], corners[(i + 1) % 4]].map(|ij| {
            [
                rect[0][ij[0]].clone(),
                rect[1][ij[1]].clone(),
                Q::zero(),
                Q::one(),
            ]
        });
        let h = crate::exact::vector::encode_homogeneous_q(&p)?;
        let controls = h
            .iter()
            .map(|p| {
                Json::Array(
                    [p[0], p[1], p[3]]
                        .map(|n| Json::Number(n.to_string()))
                        .to_vec(),
                )
            })
            .collect();
        curves.push(object([
            ("id", Json::String(format!("{id}/side/{i}"))),
            ("degree", Json::Number("1".into())),
            (
                "knots",
                Json::Array([0, 0, 1, 1].map(|n| Json::Number(n.to_string())).to_vec()),
            ),
            ("controls", Json::Array(controls)),
        ]));
    }
    Ok(object([
        ("id", Json::String(id.into())),
        ("nurbs_entities", Json::Array(curves)),
    ]))
}
fn new_slab(rect: &Bounds, contour: &str, depth: &Q, profile: &Json) -> Result<NurbsBody> {
    let recipe = checked_recipe(rect, contour, depth, profile)?;
    slab_body(rect, contour, recipe)
}
fn checked_recipe(rect: &Bounds, contour: &str, depth: &Q, profile: &Json) -> Result<Json> {
    let thickness = &rect[2][1] - &rect[2][0];
    let mut op = profile.clone();
    let Json::Object(ref mut fields) = op else {
        return Err("transverse_profile_invalid_contour");
    };
    if profile.field("id")?.text()? != contour {
        return Err("transverse_profile_identity_mismatch");
    }
    fields.insert("operation".into(), Json::String("remove".into()));
    fields.insert("operation_id".into(), Json::String(format!("{contour}-op")));
    fields.insert(
        "z_interval_mm".into(),
        Json::Array(vec![
            decimals(&(&thickness - depth.min(&thickness)))?,
            decimals(&thickness)?,
        ]),
    );
    let stock = format!("{contour}/slab");
    let recipe = object([
        ("family", Json::String("sketch_layers_v2".into())),
        ("base_operation_id", Json::String(stock.clone())),
        ("outer", rows(rect, &stock)?),
        ("operations", Json::Array(vec![op])),
        ("height_mm", decimals(&thickness)?),
    ]);
    crate::curved_skeleton::certify_separate_cut_loops(&recipe)?;
    Ok(recipe)
}
fn slab_body(rect: &Bounds, contour: &str, recipe: Json) -> Result<NurbsBody> {
    let mut body = SectionHistory::new(recipe)?.body()?;
    if !body.embedded_edges.is_empty() {
        return Err("transverse_profile_slab_embedded_edge_unsupported");
    }
    for p in &mut body.parents {
        p.id = format!("{contour}/slab/{}", p.id);
        let h = p
            .controls
            .iter()
            .map(|h| {
                let mut h = h.map(|v| Q::from_integer(v.into()));
                h[2] += &rect[2][0] * &h[3];
                h
            })
            .collect::<Vec<_>>();
        *p = p
            .replace_controls_exact(&h)
            .map_err(|_| "transverse_profile_slab_coefficients")?;
    }
    for i in &mut body.interfaces {
        for r in [&mut i.first, &mut i.second] {
            r.parent_id = format!("{contour}/slab/{}", r.parent_id);
        }
    }
    for r in &mut body.boundary_regions {
        r.region.parent_id = format!("{contour}/slab/{}", r.region.parent_id)
    }
    Ok(body)
}
fn retained_slab(stock: &NurbsBody, bounds: &Bounds, new: &Bounds, k: usize) -> Result<NurbsBody> {
    let mut b = stock.clone();
    for p in &mut b.parents {
        let scale = (&new[k][1] - &new[k][0]) / (&bounds[k][1] - &bounds[k][0]);
        let h = p
            .controls
            .iter()
            .map(|v| {
                let mut h = v.map(|v| Q::from_integer(v.into()));
                h[k] = (&h[k] - &bounds[k][0] * &h[3]) * &scale + &new[k][0] * &h[3];
                h
            })
            .collect::<Vec<_>>();
        *p = p
            .replace_controls_exact(&h)
            .map_err(|_| "transverse_profile_retained_coefficients")?;
    }
    Ok(b)
}
/// Repartition the native rectangular base at a certified clear separator,
/// rebuild the orthogonal section and replay the existing circular pocket.
pub fn transverse_profile_cut(
    before: &NurbsBody,
    section: &SectionHistory,
    previous: &[NativeOperation],
    contour: &str,
    entry_face_identity: &str,
    frame: &PocketFrame,
    depth: &Q,
    profile: &Json,
) -> Result<NurbsBody> {
    cut_with_partition::<false, false>(
        before,
        section,
        previous,
        contour,
        entry_face_identity,
        frame,
        depth,
        profile,
        false,
        false,
    )
}
/// Construct maximal straight axial parents, including partial lateral interfaces.
pub fn transverse_profile_cut_compact(
    before: &NurbsBody,
    section: &SectionHistory,
    previous: &[NativeOperation],
    contour: &str,
    entry_face_identity: &str,
    frame: &PocketFrame,
    depth: &Q,
    profile: &Json,
) -> Result<NurbsBody> {
    cut_with_partition::<false, false>(
        before,
        section,
        previous,
        contour,
        entry_face_identity,
        frame,
        depth,
        profile,
        true,
        false,
    )
}
pub(super) fn local_cut<const TANGENT: bool, const BALANCED: bool>(
    before: &NurbsBody,
    section: &SectionHistory,
    previous: &[NativeOperation],
    contour: &str,
    entry_face_identity: &str,
    frame: &PocketFrame,
    depth: &Q,
    profile: &Json,
) -> Result<NurbsBody> {
    cut_with_partition::<TANGENT, BALANCED>(
        before,
        section,
        previous,
        contour,
        entry_face_identity,
        frame,
        depth,
        profile,
        true,
        true,
    )
}
fn cut_with_partition<const TANGENT: bool, const BALANCED: bool>(
    before: &NurbsBody,
    section: &SectionHistory,
    previous: &[NativeOperation],
    contour: &str,
    entry_face_identity: &str,
    frame: &PocketFrame,
    depth: &Q,
    profile: &Json,
    compact: bool,
    local_band: bool,
) -> Result<NurbsBody> {
    crate::curved_skeleton::validate_profile(profile)?;
    if profile.field("id")?.text()? != contour {
        return Err("transverse_profile_identity_mismatch");
    }
    if !depth.is_positive() {
        return Err("transverse_profile_depth_nonpositive");
    }
    super::through_cut::validate_pocket_frame(frame)?;
    let stock_world = section.body()?;
    if stock_world.parents.len() > 1 {
        if previous.is_empty()
            && section.steps().is_empty()
            && section.caps().is_empty()
            && before == &stock_world
        {
            return perforated::cut::<TANGENT, BALANCED>(
                section,
                entry_face_identity,
                frame,
                depth,
                profile,
            );
        }
        return neighbor::cut(
            before,
            &stock_world,
            previous,
            contour,
            entry_face_identity,
            frame,
            depth,
            profile,
            compact,
        );
    }
    let stock = local(&stock_world, frame)?;
    let bounds = box_bounds(&stock, entry_face_identity)?;
    if section.steps().is_empty() && section.caps().is_empty() && previous.is_empty() {
        if before != &stock_world {
            return Err("transverse_profile_operand_mismatch");
        }
        let mut cut = new_slab(&bounds, contour, depth, profile)?;
        join::inherit(&mut cut, &stock, &bounds)?;
        world(&mut cut, frame)?;
        cut.validate_structure()?;
        return Ok(cut);
    }
    let [NativeOperation::BlindPocket { request }, suffix @ ..] = previous else {
        return Err("transverse_profile_history_class_unsupported");
    };
    if compact
        && section.steps().is_empty()
        && section.caps().is_empty()
        && matches!(
            suffix.last(),
            Some(NativeOperation::TransverseProfile { .. })
        )
    {
        return crossing::build(
            before,
            &stock_world,
            previous,
            contour,
            frame,
            depth,
            profile,
            true,
            local_band,
        );
    }
    if suffix.iter().any(|op| op.cap().is_none())
        || !section.steps().is_empty()
        || !section.caps().is_empty()
    {
        return Err("transverse_profile_history_class_unsupported");
    }
    if !dot3_q(&request.frame.normal, &frame.normal).is_zero() {
        return Err("transverse_profile_requires_orthogonal_pocket");
    }
    let current = local(before, frame)?;
    let mut first_refusal = None;
    for k in 0..3 {
        let axis = [&frame.x_axis, &frame.y_axis, &frame.normal][k];
        if !dot3_q(&request.frame.normal, axis).is_zero() {
            continue;
        }
        let a = if k == 2 {
            [-depth.clone(), Q::zero()]
        } else {
            profile_bounds(profile, k)?
        };
        let centre = std::array::from_fn(|j| {
            &request.frame.origin[j] - &frame.origin[j]
                + &request.frame.x_axis[j] * &request.pocket.centre[0]
                + &request.frame.y_axis[j] * &request.pocket.centre[1]
        });
        let projection = dot3_q(&centre, axis);
        let disk = [
            &projection - &request.pocket.radius,
            &projection + &request.pocket.radius,
        ];
        let b = protected_bounds(
            &current,
            k,
            &format!("feature/{}/floor", request.pocket.contour),
            &disk,
        )?;
        let (near, lo, hi) = if a[1] < b[0] {
            (true, &a[1], &b[0])
        } else if b[1] < a[0] {
            (false, &b[1], &a[0])
        } else {
            continue;
        };
        let split = crate::exact::simplest_rational_between(lo, hi)
            .filter(|t| t > lo && t < hi)
            .unwrap_or_else(|| (lo + hi) / Q::from_integer(2.into()));
        let mut new = bounds.clone();
        let mut keep = bounds.clone();
        new[k][usize::from(near)] = split.clone();
        keep[k][usize::from(!near)] = split.clone();
        let candidate = (|| {
            let mut a = if k == 2 {
                cartesian::slab(&new, contour, depth, profile)?
            } else {
                new_slab(&new, contour, depth, profile)?
            };
            let mut b = retained_slab(&stock, &bounds, &keep, k)?;
            join::assemble_slabs(&mut a, &mut b, &stock, k, &split, &bounds)?;
            world(&mut b, frame)?;
            let mut history = NativeHistory::new(b)?;
            for op in previous {
                history.push_operation(op.clone(), None)?;
            }
            Ok(history.body().clone())
        })();
        match candidate {
            Ok(body) => return Ok(body),
            Err(e) => {
                first_refusal.get_or_insert(e);
            }
        }
    }
    if first_refusal.is_none() {
        match crossing::build(
            before,
            &stock_world,
            previous,
            contour,
            frame,
            depth,
            profile,
            compact,
            local_band,
        ) {
            Ok(body) => return Ok(body),
            Err(
                "crossing_nonrational_trim"
                | "transverse_profile_backing_chart_unsupported"
                | "crossing_rectangle_must_reach_pocket_diameter"
                | "crossing_rectangle_must_intersect_wall_and_floor",
            ) => {}
            Err(reason) => return Err(reason),
        }
    }
    Err(first_refusal.unwrap_or("transverse_profile_no_certified_separator"))
}
