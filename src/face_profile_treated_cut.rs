//! Through-cuts in a stack of nested, axis-aligned rectangular sections.
//! The authored wall stays fixed; only the outer row follows the source
//! volume. At each height the enclosure and the hole are disjoint simple
//! loops. Positive local degree and cancellation of all sewn radial sides
//! give winding number one in the annulus and zero in the hole.
use super::{profile_blocks, FaceProfileExtrusion};
use crate::{
    bracket::BracketBlock,
    bracket_json,
    exact::{
        bezier::{split, Q},
        planar::{cross2, sub, Point},
        vector::encode_homogeneous_q,
    },
    incidence::{enumerate_faces, BlockSide},
    json::{object, Json},
};
use num_traits::Zero;
use std::collections::BTreeMap;

type Result<T> = std::result::Result<T, &'static str>;
type Bounds = [[Q; 2]; 3];
type Rows = [Vec<Point>; 2];
fn coordinate(h: &[i64; 4], a: usize) -> Q {
    Q::new(h[a].into(), h[3].into())
}
fn ijk(b: &BracketBlock, index: [usize; 3]) -> &[i64; 4] {
    &b.controls[(index[0] * (b.degrees[1] + 1) + index[1]) * (b.degrees[2] + 1) + index[2]]
}
struct Section {
    limits: Bounds,
    weight: i64,
}

/// Reindex the source tensor in increasing world-axis order. This view does
/// not change any physical point or stored parent. The source-side map also
/// transfers lineage when the cut normal is a permuted or reversed axis.
fn world_sections(
    source: &BracketBlock,
    a: usize,
) -> Result<(Vec<Section>, crate::edge_ops::cartesian_axes::CartesianAxes)> {
    use crate::edge_ops::cartesian_axes::CartesianAxes;
    let axes = (0..3)
        .find_map(|p| CartesianAxes::layer(source, p, a))
        .ok_or("profile_cut_source_is_not_a_rectangular_sweep")?;
    let degrees = std::array::from_fn(|w| source.degrees[axes.source_side(w, false).0]);
    let mut controls = Vec::with_capacity(source.controls.len());
    for i in 0..=degrees[0] {
        for j in 0..=degrees[1] {
            for k in 0..=degrees[2] {
                let w = [i, j, k];
                let ijk_source = std::array::from_fn(|p| {
                    let at = w[axes.world[p]];
                    if axes.sign[p] > 0 {
                        at
                    } else {
                        source.degrees[p] - at
                    }
                });
                controls.push(*ijk(source, ijk_source));
            }
        }
    }
    let view = BracketBlock {
        id: source.id.clone(),
        degrees,
        controls,
    };
    Ok((sections(&view, a)?, axes))
}

fn sections(source: &BracketBlock, a: usize) -> Result<Vec<Section>> {
    if !(1..=2).contains(&source.degrees[a])
        || (0..3).any(|i| i != a && source.degrees[i] != 1)
        || source.controls.len() != 4 * (source.degrees[a] + 1)
    {
        return Err("profile_cut_requires_rectangular_axial_layers");
    }
    let mut result = Vec::new();
    for k in 0..=source.degrees[a] {
        let corner = |side: usize| {
            let mut idx = [side; 3];
            idx[a] = k;
            ijk(source, idx)
        };
        let limits: Bounds =
            std::array::from_fn(|i| [coordinate(corner(0), i), coordinate(corner(1), i)]);
        let weight = corner(0)[3];
        for i in 0..2 {
            for j in 0..2 {
                let mut idx = [0; 3];
                idx[a] = k;
                idx[(a + 1) % 3] = i;
                idx[(a + 2) % 3] = j;
                let h = ijk(source, idx);
                if h[3] != weight
                    || (0..3)
                        .any(|d| coordinate(h, d) != limits[d][if d == a { 0 } else { idx[d] }])
                {
                    return Err("profile_cut_source_is_not_a_rectangular_sweep");
                }
            }
        }
        if limits
            .iter()
            .enumerate()
            .any(|(i, [l, h])| i != a && l >= h)
        {
            return Err("profile_cut_collapsed_rectangle");
        }
        result.push(Section { limits, weight });
    }
    // A positive rational Bezier interpolant of a non-decreasing control
    // polygon grows strictly in the open interval if its ends differ.
    if result
        .windows(2)
        .any(|s| s[0].limits[a][0] > s[1].limits[a][0])
        || result.first().unwrap().limits[a][0] >= result.last().unwrap().limits[a][0]
    {
        return Err("profile_cut_source_height_not_strictly_monotone");
    }
    Ok(result)
}

fn bounds(blocks: &[BracketBlock]) -> Result<Bounds> {
    let first = blocks
        .first()
        .and_then(|b| b.controls.first())
        .ok_or("profile_cut_empty_stock")?;
    if first[3] <= 0 {
        return Err("profile_cut_nonpositive_weight");
    }
    let mut limits = std::array::from_fn(|d| [coordinate(first, d), coordinate(first, d)]);
    for h in blocks.iter().flat_map(|b| &b.controls) {
        if h[3] <= 0 {
            return Err("profile_cut_nonpositive_weight");
        }
        for (d, [lo, hi]) in limits.iter_mut().enumerate() {
            let v = coordinate(h, d);
            if v < *lo {
                *lo = v.clone()
            }
            if v > *hi {
                *hi = v
            }
        }
    }
    Ok(limits)
}

fn axis_of_cut(r: &FaceProfileExtrusion) -> Result<(usize, bool)> {
    let a = (0..3)
        .find(|&i| r.frame[3][i].abs() == 1.0)
        .ok_or("profile_cut_requires_cartesian_axis")?;
    if (0..3).any(|i| i != a && r.frame[3][i] != 0.) {
        return Err("profile_cut_requires_cartesian_axis");
    }
    Ok((a, r.frame[3][a] > 0.))
}

/// Compare polynomial tangent and radial fields using exact Bernstein hulls.
/// Equal section weights are verified on the stored net, so signed planar
/// cross products are bilinear in two convex combinations of these vectors.
fn planar_certificate(rows: &[Rows], positive: bool, budget: usize) -> Result<()> {
    let radial: Vec<_> = rows
        .iter()
        .flat_map(|r| r[1].iter().zip(&r[0]).map(|(i, o)| sub(i, o)))
        .collect();
    let positive_cross = rows.iter().flatten().flat_map(|r| r.windows(2)).all(|p| {
        let t = sub(&p[1], &p[0]);
        radial.iter().all(|d| {
            if positive {
                cross2(&t, d) > Q::zero()
            } else {
                cross2(&t, d) < Q::zero()
            }
        })
    });
    if positive_cross {
        return Ok(());
    }
    if budget == 0 {
        return Err("profile_cut_planar_jacobian_indeterminate");
    }
    let half = Q::new(1.into(), 2.into());
    let mut l = Vec::new();
    let mut r = Vec::new();
    for [o, i] in rows {
        let (ol, or) = split(o, &half);
        let (il, ir) = split(i, &half);
        l.push([ol, il]);
        r.push([or, ir]);
    }
    planar_certificate(&l, positive, budget - 1)?;
    planar_certificate(&r, positive, budget - 1)
}

fn compose(
    profile: &BracketBlock,
    planes: &[Section],
    a: usize,
    positive: bool,
    stock: &Bounds,
    id: String,
) -> Result<BracketBlock> {
    let [p, 1, 1] = profile.degrees else {
        return Err("profile_cut_requires_ruled_annular_sectors");
    };
    let n = planes.len() - 1;
    let mut net = Vec::new();
    let transverse = [(a + 1) % 3, (a + 2) % 3];
    for i in 0..=p {
        for j in 0..2 {
            let h = ijk(profile, [i, j, 0]);
            let end = ijk(profile, [i, j, 1]);
            if h[3] != end[3]
                || coordinate(h, a) != stock[a][usize::from(!positive)]
                || coordinate(end, a) != stock[a][usize::from(positive)]
                || transverse.iter().any(|&d| h[d] != end[d])
            {
                return Err("profile_cut_requires_axial_extrusion");
            }
            for k in 0..=n {
                let plane = &planes[if positive { k } else { n - k }];
                let weight = Q::from_integer((i128::from(h[3]) * i128::from(plane.weight)).into());
                let mut v: [Q; 4] = std::array::from_fn(|_| weight.clone());
                v[a] = &plane.limits[a][0] * &weight;
                for d in transverse {
                    let x = coordinate(h, d);
                    let [l, u] = &plane.limits[d];
                    if j == 1 && (&x <= l || &x >= u) {
                        return Err("profile_cut_interacts_with_treated_rim");
                    }
                    let target = if j == 0 {
                        let [min, max] = &stock[d];
                        l + (x - min) * (u - l) / (max - min)
                    } else {
                        x
                    };
                    v[d] = target * &weight;
                }
                net.push(v);
            }
        }
    }
    let block = BracketBlock {
        id,
        degrees: [p, 1, n],
        controls: encode_homogeneous_q(&net)?,
    };
    if profile
        .controls
        .iter()
        .any(|h| h[3] != profile.controls[0][3])
    {
        // At fixed height the rectangle limits are common to every sector:
        // the composed denominator factors into the planar and axial weights.
        // The hole is unchanged and each outer side stays on its rectangle.
        // Variable planar weights require the rational Jacobian on the stored
        // volume; ordinary polynomial differences of Euclidean controls do
        // not bound the derivative of these rational rows.
        use crate::geometric_orientation_certificate::{
            certify_geometric_orientation, InteriorOrientation,
        };
        let proof = certify_geometric_orientation(block.degrees, &block.controls);
        return match proof.orientation {
            InteriorOrientation::Positive => Ok(block),
            InteriorOrientation::Negative => Err("profile_cut_negative_rational_jacobian"),
            InteriorOrientation::Indeterminate => {
                Err("profile_cut_rational_jacobian_indeterminate")
            }
        };
    }
    let rows = (0..=n)
        .map(|k| {
            std::array::from_fn(|j| {
                (0..=p)
                    .map(|i| {
                        let h = ijk(&block, [i, j, k]);
                        transverse.map(|d| coordinate(h, d))
                    })
                    .collect()
            })
        })
        .collect::<Vec<_>>();
    planar_certificate(&rows, positive, 8)?;
    Ok(block)
}

struct Owner {
    layer: String,
    axial_param: usize,
    axial_positive: bool,
    wall_axis: usize,
    wall_upper: bool,
    curve: String,
}

fn outside_of_profile(b: &BracketBlock, stock: &Bounds, a: usize) -> Result<(usize, bool)> {
    let mut found = None;
    for d in (0..3).filter(|&d| d != a) {
        for j in 0..2 {
            if (0..=b.degrees[0]).all(|i| coordinate(ijk(b, [i, 0, 0]), d) == stock[d][j])
                && found.replace((d, j == 1)).is_some()
            {
                return Err("profile_cut_ambiguous_enclosure_side");
            }
        }
    }
    found.ok_or("profile_cut_enclosure_does_not_match_stock")
}

fn face_rows(
    current: &Json,
    exterior: &[BlockSide],
    owners: &BTreeMap<String, Owner>,
    positive: bool,
    operation: &str,
) -> Result<Vec<Json>> {
    let originals = current.field("design_faces")?.items()?;
    let mut rows = Vec::new();
    for side in exterior {
        let o = owners
            .get(&side.block)
            .ok_or("profile_cut_missing_patch_owner")?;
        let label =
            |axis: usize, upper: bool| format!("{}{}", ["u", "v", "w"][axis], u8::from(upper));
        let inherited = match (side.axis, side.upper) {
            (1, false) => Some(label(o.wall_axis, o.wall_upper)),
            (2, upper) => Some(label(
                o.axial_param,
                upper == (positive == o.axial_positive),
            )),
            (1, true) => None,
            _ => return Err("profile_cut_uncancelled_interface"),
        };
        let row = if let Some(source) = inherited {
            originals
                .iter()
                .find(|r| {
                    r.field("block").and_then(Json::text) == Ok(&o.layer)
                        && r.field("side").and_then(Json::text) == Ok(source.as_str())
                })
                .ok_or("profile_cut_missing_source_lineage")?
                .clone()
        } else {
            object([
                (
                    "feature",
                    Json::String(crate::edge_ops::request::design_face_name(
                        operation,
                        "through_wall",
                        Some(&o.curve),
                    )),
                ),
                (
                    "lineage",
                    object([
                        ("operation_id", Json::String(operation.into())),
                        ("role", Json::String("through_wall".into())),
                        ("sketch_entity_id", Json::String(o.curve.clone())),
                    ]),
                ),
            ])
        };
        row.field("lineage")?.field("operation_id")?.text()?;
        let Json::Object(mut field) = row else {
            return Err("profile_cut_invalid_face_row");
        };
        // This address belongs to the source projection. The new material
        // sector has its own parent region; only design provenance carries over.
        field.remove("parent_region");
        field.insert("block".into(), Json::String(side.block.clone()));
        field.insert("side".into(), Json::String(label(side.axis, side.upper)));
        rows.push(Json::Object(field));
    }
    Ok(rows)
}

/// Compose an audited, through-going profile with a stack of native
/// rectangular sections (straight material, rolled cap or bevel). The stock
/// request is expressed in world coordinates. Returns the current geometry;
/// the caller stores this operation in the native history for replay.
pub fn cut_treated_rectangular_stock(
    current: &Json,
    through_stock: &FaceProfileExtrusion,
    operation_id: &str,
    span_entity_ids: &[String],
) -> Result<Json> {
    crate::face_profile_lineage::validate_identity(operation_id)?;
    for s in span_entity_ids {
        crate::face_profile_lineage::validate_identity(s)?;
    }
    let through = through_stock;
    if through.operation != "cut"
        || !through.depth.is_finite()
        || !through.thickness.is_finite()
        || through.thickness <= 0.
        || through.depth < through.thickness
    {
        return Err("profile_cut_requires_through_depth");
    }
    if current.field("design_faces")?.items()?.iter().any(|r| {
        r.field("lineage")
            .and_then(|l| l.field("operation_id"))
            .and_then(Json::text)
            == Ok(operation_id)
    }) {
        return Err("profile_cut_operation_identity_already_exists");
    }
    if !through.tolerance.is_finite()
        || through.tolerance <= 0.0
        || through.tolerance > crate::tolerance::approx_mm()
        || !through.frame.iter().flatten().all(|v| v.is_finite())
        || through
            .bounds
            .iter()
            .any(|b| !b[0].is_finite() || !b[1].is_finite() || b[0] >= b[1])
    {
        return Err("invalid_profile_cut_frame_or_tolerance");
    }
    let (a, positive) = axis_of_cut(through)?;
    let mut local = through.clone();
    let origin = crate::edge_treatment_complex::frame_origin_z_mm(current)?;
    local.frame[0][2] -= origin as f64;
    if super::frame_rounding_bound(&local)? > local.tolerance * 0.25 {
        return Err("face_frame_rationalization_exceeds_declared_tolerance");
    }
    let (profile, curves) = profile_blocks(
        &local,
        Some(span_entity_ids),
        super::EnclosureLayout::Historical,
    )?;
    let source = bracket_json::decode_blocks(current)?;
    let stock = bounds(&source)?;
    if bounds(&profile)? != stock {
        return Err("profile_cut_enclosing_stock_mismatch");
    }
    let mut spans = Vec::new();
    let mut owners = BTreeMap::new();
    let mut intervals = Vec::new();
    for layer in &source {
        let (planes, axes) = world_sections(layer, a)?;
        let (axial_param, axial_positive) = axes.source_side(a, true);
        intervals.push([
            planes[0].limits[a][0].clone(),
            planes.last().unwrap().limits[a][0].clone(),
        ]);
        for (index, (section, (entity, inner_upper))) in profile.iter().zip(&curves).enumerate() {
            if !inner_upper {
                return Err("profile_cut_source_wall_not_on_inner_row");
            }
            let (wa, wh) = outside_of_profile(section, &stock, a)?;
            let (wall_axis, wall_upper) = axes.source_side(wa, wh);
            let id = format!("{}:cut-sector-{index}", layer.id);
            let block = compose(section, &planes, a, positive, &stock, id.clone())?;
            owners.insert(
                id,
                Owner {
                    layer: layer.id.clone(),
                    axial_param,
                    axial_positive,
                    wall_axis,
                    wall_upper,
                    curve: entity.clone().ok_or("profile_cut_missing_sketch_entity")?,
                },
            );
            spans.push(block);
        }
    }
    intervals.sort();
    if intervals.windows(2).any(|s| s[0][1] != s[1][0]) {
        return Err("profile_cut_layers_not_a_stack");
    }
    let incidence = enumerate_faces(&spans)?;
    if !incidence.collapsed.is_empty() {
        return Err("profile_cut_unexpected_collapsed_face");
    }
    let rows = face_rows(
        current,
        &incidence.exterior,
        &owners,
        positive,
        operation_id,
    )?;
    let mut output = object([
        (
            "schema",
            Json::String("audited_treated_block_complex_v1".into()),
        ),
        ("blocks", bracket_json::encode_blocks(spans)),
        ("topology", bracket_json::topology(&incidence)),
        ("design_faces", Json::Array(rows)),
    ]);
    if let (Ok(frame), Json::Object(f)) = (current.field("frame_origin_z_mm"), &mut output) {
        f.insert("frame_origin_z_mm".into(), frame.clone());
    }
    let shell = crate::boundary_shell::shell_from_faces_unclassified(
        &output,
        &Json::Null,
        "face_profile_through_cut",
    )?;
    if shell.components.len() != 1 {
        return Err("profile_cut_shell_is_disconnected");
    }
    Ok(output)
}
