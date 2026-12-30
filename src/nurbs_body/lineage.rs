//! Transfer semantic faces by exact traces or exact planar material coverage.

use super::{geometry::*, *};
use crate::exact::{
    bezier::Q,
    planar::{clip, signed_area},
};
use crate::incidence::Orientation;
use num_traits::{Signed, Zero};

impl DesignBoundaryRegion {
    /// An extrusion side keeps the source sketch and curve identity.
    /// A circular entity may have a final numeric arc index.
    pub(crate) fn sketch_side(&self, op: &str, sketch: Option<u64>, curve: &str) -> bool {
        let Ok(entity) = self.lineage.field("sketch_entity_id").and_then(Json::text) else {
            return false;
        };
        let mut path = entity.split('/');
        if path.next() != Some(op) || curve.is_empty() {
            return false;
        }
        let Some(id) = path
            .next()
            .and_then(|n| n.strip_prefix("sketch-"))
            .and_then(|n| n.parse::<u64>().ok())
        else {
            return false;
        };
        sketch.is_none_or(|v| v == id)
            && path.next() == Some(curve)
            && path.next().is_none_or(|s| s.parse::<usize>().is_ok())
            && path.next().is_none()
    }
}

pub(crate) fn source_pieces(
    source: &NurbsBody,
) -> Result<Vec<(FacePiece, DesignBoundaryRegion)>, &'static str> {
    let mut result = Vec::new();
    for parent in &source.parents {
        for face in pieces(parent)? {
            let matches = source
                .boundary_regions
                .iter()
                .filter(|r| contains(&r.region, &face.region))
                .collect::<Vec<_>>();
            if matches.len() > 1 {
                return Err("ambiguous source-face lineage");
            }
            if let Some(region) = matches.first() {
                result.push((face, (*region).clone()));
            }
        }
    }
    Ok(result)
}

fn metadata_for(source: &DesignBoundaryRegion, region: BoundaryRegion) -> DesignBoundaryRegion {
    DesignBoundaryRegion {
        region,
        feature: source.feature.clone(),
        lineage: source.lineage.clone(),
        metadata: source.metadata.clone(),
    }
}

fn tangent_axes(normal: usize) -> [usize; 2] {
    match normal {
        0 => [1, 2],
        1 => [0, 2],
        _ => [0, 1],
    }
}

/// Old local tangent -> new local tangent. N2 swaps before applying flips in
/// the output coordinates, so the flip belongs to this new local index.
fn output_axis(orientation: Orientation, old: usize) -> usize {
    if orientation.swap {
        1 - old
    } else {
        old
    }
}

fn source_parameters(
    old: &BoundaryRegion,
    semantic: &BoundaryRegion,
    o: Orientation,
) -> Result<[[Q; 2]; 2], &'static str> {
    if !contains(semantic, old) {
        return Err("source trace is outside its semantic region");
    }
    Ok(std::array::from_fn(|b| {
        let [lo, hi] = semantic.domain[b].map(q);
        let mut interval = old.domain[b].map(|t| (q(t) - &lo) / (&hi - &lo));
        let a = output_axis(o, b);
        if if a == 0 { o.flip_first } else { o.flip_second } {
            interval.swap(0, 1);
        }
        interval
    }))
}

pub(crate) fn transported_metadata(
    source: &NurbsBody,
    semantic: &DesignBoundaryRegion,
    old: &BoundaryRegion,
    new: &BoundaryRegion,
    orientation: Orientation,
) -> Result<Json, &'static str> {
    let Json::Object(mut metadata) = semantic.metadata.clone() else {
        return Err("source-face metadata must be an object");
    };
    let old_axes = tangent_axes(old.axis);
    let new_axes = tangent_axes(new.axis);
    let mut axis = metadata
        .get("source_parameter_axis")
        .map(Json::number::<usize>)
        .transpose()?;
    if axis.is_some_and(|a| !old_axes.contains(&a)) {
        return Err("source-domain parameter axis is not tangent to its source face");
    }
    let parameters = source_parameters(old, &semantic.region, orientation)?;
    let domain = metadata.get("source_domain").cloned();
    if domain.is_some() && axis.is_none() && parameters[0] != parameters[1] {
        let cells = source
            .parent(&old.parent_id)?
            .extract_bezier()
            .map_err(|_| "source-domain axis extraction failed")?;
        axis = Some(
            super::views::infer_source_axis(source, &cells, &semantic.region)
                .map_err(|_| "ambiguous source-domain parameter axis during preparation")?,
        );
    }
    let local = axis.map(|axis| old_axes.iter().position(|a| *a == axis).unwrap());
    if let Some(b) = local {
        metadata.insert(
            "source_parameter_axis".into(),
            codec::number(new_axes[output_axis(orientation, b)]),
        );
    }
    if let Some(domain) = domain {
        // If both normalized transports are identical, interval composition
        // is independent of the unspecified source axis; no axis is invented.
        metadata.insert(
            "source_domain".into(),
            super::source_domain::compose(domain, parameters[local.unwrap_or(0)].clone())?,
        );
    }
    Ok(Json::Object(metadata))
}

pub(crate) fn inherit(
    face: &FacePiece,
    parents: &[NurbsVolume],
    source: &NurbsBody,
    candidates: &[(FacePiece, DesignBoundaryRegion)],
) -> Result<DesignBoundaryRegion, &'static str> {
    let parent = parents
        .iter()
        .find(|p| p.id == face.region.parent_id)
        .ok_or("missing prepared parent")?;
    let key = corner_key(face);
    for (old, semantic) in candidates {
        if key != corner_key(old) {
            continue;
        }
        let Some(orientation) = full_orientation(face, old) else {
            continue;
        };
        let link = VolumeInterface {
            first: face.region.clone(),
            second: old.region.clone(),
            orientation,
        };
        if link
            .compare(parent, source.parent(&old.region.parent_id)?)
            .is_ok()
        {
            let mut result = metadata_for(semantic, face.region.clone());
            result.metadata =
                transported_metadata(source, semantic, &old.region, &face.region, orientation)?;
            return Ok(result);
        }
    }
    inherit_planar(face, candidates)
}

/// True when the corner boxes of two faces are strictly separated along some
/// axis. Both faces are the polygons of their corners, so their intersection
/// is then empty and its area is exactly zero.
fn boxes_disjoint(
    a: &[crate::exact::frame::Point3; 4],
    b: &[crate::exact::frame::Point3; 4],
) -> bool {
    (0..3).any(|axis| {
        let (a_min, a_max) = (
            a.iter().map(|p| &p[axis]).min().unwrap(),
            a.iter().map(|p| &p[axis]).max().unwrap(),
        );
        let (b_min, b_max) = (
            b.iter().map(|p| &p[axis]).min().unwrap(),
            b.iter().map(|p| &p[axis]).max().unwrap(),
        );
        a_max < b_min || b_max < a_min
    })
}

fn inherit_planar(
    face: &FacePiece,
    candidates: &[(FacePiece, DesignBoundaryRegion)],
) -> Result<DesignBoundaryRegion, &'static str> {
    let frame = face
        .planar
        .as_ref()
        .ok_or("new exterior trace has no source design face")?;
    let polygon = face
        .corners
        .iter()
        .map(|p| frame.coordinates(p))
        .collect::<Result<Vec<_>, _>>()?;
    let target = signed_area(&polygon).abs();
    let mut covered = Q::zero();
    let mut selected: Option<&DesignBoundaryRegion> = None;
    for (old, semantic) in candidates
        .iter()
        .filter(|(p, _)| p.planar.is_some() && !boxes_disjoint(&face.corners, &p.corners))
    {
        let Ok(mut boundary) = old
            .corners
            .iter()
            .map(|p| frame.coordinates(p))
            .collect::<Result<Vec<_>, _>>()
        else {
            continue;
        };
        if signed_area(&boundary) < Q::zero() {
            boundary.reverse();
        }
        let area = signed_area(&clip(&polygon, &boundary)).abs();
        if area.is_zero() {
            continue;
        }
        if semantic.metadata.field("source_domain").is_ok() {
            return Err("nonrectangular source-domain transport is not represented");
        }
        if let Some(previous) = selected {
            if previous.feature != semantic.feature
                || previous.lineage != semantic.lineage
                || previous.metadata != semantic.metadata
            {
                return Err("prepared face crosses distinct source-design lineage");
            }
        } else {
            selected = Some(semantic)
        }
        covered += area;
    }
    if covered != target {
        return Err("prepared exterior face does not exactly cover source design material");
    }
    Ok(metadata_for(
        selected.ok_or("uncovered exterior face")?,
        face.region.clone(),
    ))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{bracket::BracketBlock, json::object};

    fn r(n: i128, d: i128) -> Ratio {
        Ratio::new(n, d).unwrap()
    }
    fn cube() -> NurbsVolume {
        let mut controls = Vec::new();
        for i in 0..=1 {
            for j in 0..=1 {
                for k in 0..=1 {
                    controls.push([i, j, k, 1]);
                }
            }
        }
        NurbsVolume::from_bezier(&BracketBlock {
            id: "source".into(),
            degrees: [1; 3],
            controls,
        })
        .unwrap()
    }
    fn source(parent: NurbsVolume) -> NurbsBody {
        let mut regions = Vec::new();
        for axis in 0..3 {
            for upper in [false, true] {
                regions.push(DesignBoundaryRegion {
                    region: BoundaryRegion::whole(&parent, axis, upper).unwrap(),
                    feature: format!("face:{axis}:{upper}"),
                    lineage: Json::Null,
                    metadata: object([]),
                });
            }
        }
        NurbsBody {
            parents: vec![parent],
            interfaces: Vec::new(),
            boundary_regions: regions,
            embedded_edges: Vec::new(),
        }
    }
    fn domain() -> Json {
        let value = |n: i128| {
            object([
                ("numerator", codec::number(n)),
                ("denominator", codec::number(1)),
            ])
        };
        object([
            ("entity_id", codec::text("retained entity")),
            ("source_span_index", codec::number(4)),
            (
                "oriented_subinterval",
                Json::Array(vec![value(10), value(-2)]),
            ),
            ("orientation_reversed", Json::Bool(true)),
        ])
    }
    fn assign(source: &mut NurbsBody, normal: usize, upper: bool, axis: Option<usize>) {
        let face = source
            .boundary_regions
            .iter_mut()
            .find(|f| f.region.axis == normal && f.region.upper == upper)
            .unwrap();
        let mut metadata = std::collections::BTreeMap::from([
            ("source_domain".into(), domain()),
            ("custom_tag".into(), codec::text("preserved")),
        ]);
        if let Some(axis) = axis {
            metadata.insert("source_parameter_axis".into(), codec::number(axis));
        }
        face.metadata = Json::Object(metadata);
    }
    fn permutation_sign(permutation: [usize; 3]) -> bool {
        (0..3)
            .flat_map(|i| (i + 1..3).map(move |j| (i, j)))
            .filter(|(i, j)| permutation[*i] > permutation[*j])
            .count()
            % 2
            == 1
    }
    /// Reorders stored controls only. One normal reversal retains positive
    /// volume orientation without imposing a particular face-normal axis.
    fn oriented(
        block: &BracketBlock,
        old_normal: usize,
        new_normal: usize,
        old_upper: bool,
        o: Orientation,
    ) -> (NurbsVolume, bool) {
        let old_axes = tangent_axes(old_normal);
        let new_axes = tangent_axes(new_normal);
        let mut permutation = [0; 3];
        permutation[new_normal] = old_normal;
        for a in 0..2 {
            permutation[new_axes[a]] = old_axes[if o.swap { 1 - a } else { a }];
        }
        let mut flips = [false; 3];
        flips[new_axes[0]] = o.flip_first;
        flips[new_axes[1]] = o.flip_second;
        flips[new_normal] = permutation_sign(permutation) ^ o.flip_first ^ o.flip_second;
        let degrees = permutation.map(|a| block.degrees[a]);
        let mut controls = Vec::new();
        for i in 0..=degrees[0] {
            for j in 0..=degrees[1] {
                for k in 0..=degrees[2] {
                    let at = [i, j, k];
                    let mut old = [0; 3];
                    for a in 0..3 {
                        old[permutation[a]] = if flips[a] { degrees[a] - at[a] } else { at[a] };
                    }
                    controls.push(
                        block.controls[(old[0] * (block.degrees[1] + 1) + old[1])
                            * (block.degrees[2] + 1)
                            + old[2]],
                    );
                }
            }
        }
        (
            NurbsVolume::from_bezier(&BracketBlock {
                id: "candidate".into(),
                degrees,
                controls,
            })
            .unwrap(),
            old_upper ^ flips[new_normal],
        )
    }
    fn value(json: &Json) -> Q {
        Q::new(
            json.field("numerator")
                .unwrap()
                .number::<i128>()
                .unwrap()
                .into(),
            json.field("denominator")
                .unwrap()
                .number::<i128>()
                .unwrap()
                .into(),
        )
    }

    #[test]
    fn exact_lineage_remaps_normal_axes_all_orientations_and_source_subspans() {
        let parent = cube()
            .insert_knot(1, r(1, 4), 1)
            .unwrap()
            .insert_knot(2, r(1, 2), 1)
            .unwrap();
        let cell = parent
            .extract_bezier()
            .unwrap()
            .into_iter()
            .find(|c| c.domain[1][0] == r(1, 4) && c.domain[2][0] == r(1, 2))
            .unwrap();
        for source_axis in [1, 2] {
            for normal in 0..3 {
                for mask in 0..8 {
                    let o = Orientation {
                        swap: mask & 1 != 0,
                        flip_first: mask & 2 != 0,
                        flip_second: mask & 4 != 0,
                    };
                    let mut original = source(parent.clone());
                    assign(&mut original, 0, true, Some(source_axis));
                    let before = original.to_json().to_string();
                    let (candidate, upper) = oriented(&cell.block, 0, normal, true, o);
                    let face = pieces(&candidate)
                        .unwrap()
                        .into_iter()
                        .find(|f| f.region.axis == normal && f.region.upper == upper)
                        .unwrap();
                    let inherited = inherit(
                        &face,
                        std::slice::from_ref(&candidate),
                        &original,
                        &source_pieces(&original).unwrap(),
                    )
                    .unwrap();
                    let new_axis = inherited
                        .metadata
                        .field("source_parameter_axis")
                        .unwrap()
                        .number::<usize>()
                        .unwrap();
                    assert_ne!(new_axis, normal);
                    let source_domain = inherited.metadata.field("source_domain").unwrap();
                    let interval = source_domain
                        .field("oriented_subinterval")
                        .unwrap()
                        .items()
                        .unwrap();
                    // Independent physical oracle: the original box's source parameter
                    // is its corresponding Cartesian coordinate, regardless of axes.
                    for end in 0..2 {
                        let mut parameters = [r(1, 2); 3];
                        parameters[normal] = if upper { Ratio::one() } else { Ratio::zero() };
                        parameters[new_axis] = r(end as i128, 1);
                        let position = candidate.evaluate(parameters).unwrap().point;
                        assert_eq!(
                            value(&interval[end]),
                            Q::from_integer(10.into())
                                - Q::from_integer(12.into()) * &position[source_axis],
                            "source axis {source_axis}, normal {normal}, orientation {mask}"
                        );
                    }
                    assert_eq!(
                        source_domain
                            .field("orientation_reversed")
                            .unwrap()
                            .bool()
                            .unwrap(),
                        value(&interval[1]) < value(&interval[0])
                    );
                    assert_eq!(
                        source_domain.field("entity_id").unwrap().text().unwrap(),
                        "retained entity"
                    );
                    assert_eq!(
                        inherited
                            .metadata
                            .field("custom_tag")
                            .unwrap()
                            .text()
                            .unwrap(),
                        "preserved"
                    );
                    assert_eq!(original.to_json().to_string(), before);
                }
            }
        }
    }

    #[test]
    fn exact_lineage_infers_curve_axis_and_reverses_restricted_source_interval() {
        let mut controls = Vec::new();
        for i in 0..=2 {
            for j in 0..=1 {
                for k in 0..=1 {
                    controls.push([i, 2 * j + if i == 2 { 2 } else { 0 }, 2 * k, 2]);
                }
            }
        }
        let parent = NurbsVolume::from_bezier(&BracketBlock {
            id: "curved".into(),
            degrees: [2, 1, 1],
            controls,
        })
        .unwrap()
        .insert_knot(0, r(1, 3), 1)
        .unwrap()
        .insert_knot(2, r(1, 2), 1)
        .unwrap();
        let cell = parent
            .extract_bezier()
            .unwrap()
            .into_iter()
            .find(|c| c.domain[0][0] == r(1, 3) && c.domain[2][0] == r(0, 1))
            .unwrap();
        let mut original = source(parent);
        assign(&mut original, 1, false, None);
        let o = Orientation {
            swap: true,
            flip_first: false,
            flip_second: true,
        };
        let (candidate, upper) = oriented(&cell.block, 1, 2, false, o);
        let face = pieces(&candidate)
            .unwrap()
            .into_iter()
            .find(|f| f.region.axis == 2 && f.region.upper == upper)
            .unwrap();
        let inherited = inherit(
            &face,
            std::slice::from_ref(&candidate),
            &original,
            &source_pieces(&original).unwrap(),
        )
        .unwrap();
        assert_eq!(
            inherited
                .metadata
                .field("source_parameter_axis")
                .unwrap()
                .number::<usize>()
                .unwrap(),
            1
        );
        let domain = inherited.metadata.field("source_domain").unwrap();
        let endpoints = domain
            .field("oriented_subinterval")
            .unwrap()
            .items()
            .unwrap();
        assert_eq!(
            [value(&endpoints[0]), value(&endpoints[1])],
            [Q::from_integer((-2).into()), Q::from_integer(6.into())]
        );
        assert!(!domain
            .field("orientation_reversed")
            .unwrap()
            .bool()
            .unwrap());
    }

    #[test]
    fn ambiguous_and_invalid_source_axes_refuse_without_changing_source() {
        let parent = cube().insert_knot(1, r(1, 4), 1).unwrap();
        let cell = parent.extract_bezier().unwrap().remove(0);
        let mut original = source(parent);
        assign(&mut original, 0, true, None);
        let (candidate, upper) = oriented(
            &cell.block,
            0,
            2,
            true,
            Orientation {
                swap: true,
                flip_first: false,
                flip_second: true,
            },
        );
        let face = pieces(&candidate)
            .unwrap()
            .into_iter()
            .find(|f| f.region.axis == 2 && f.region.upper == upper)
            .unwrap();
        let before = original.to_json().to_string();
        assert!(inherit(
            &face,
            std::slice::from_ref(&candidate),
            &original,
            &source_pieces(&original).unwrap()
        )
        .unwrap_err()
        .contains("ambiguous source-domain"));
        assert_eq!(original.to_json().to_string(), before);
        assign(&mut original, 0, true, Some(0));
        assert!(inherit(
            &face,
            std::slice::from_ref(&candidate),
            &original,
            &source_pieces(&original).unwrap()
        )
        .unwrap_err()
        .contains("not tangent"));
    }

    #[test]
    fn identical_parameter_transports_do_not_invent_an_ambiguous_source_axis() {
        let parent = cube();
        let cell = parent.extract_bezier().unwrap().remove(0);
        let mut original = source(parent);
        assign(&mut original, 0, true, None);
        let (candidate, upper) = oriented(
            &cell.block,
            0,
            2,
            true,
            Orientation {
                swap: true,
                flip_first: true,
                flip_second: true,
            },
        );
        let face = pieces(&candidate)
            .unwrap()
            .into_iter()
            .find(|f| f.region.axis == 2 && f.region.upper == upper)
            .unwrap();
        let inherited = inherit(
            &face,
            std::slice::from_ref(&candidate),
            &original,
            &source_pieces(&original).unwrap(),
        )
        .unwrap();
        assert!(inherited.metadata.field("source_parameter_axis").is_err());
        let domain = inherited.metadata.field("source_domain").unwrap();
        let interval = domain
            .field("oriented_subinterval")
            .unwrap()
            .items()
            .unwrap();
        assert_eq!(
            [value(&interval[0]), value(&interval[1])],
            [Q::from_integer((-2).into()), Q::from_integer(10.into())]
        );
        assert!(!domain
            .field("orientation_reversed")
            .unwrap()
            .bool()
            .unwrap());
    }

    #[test]
    fn planar_lineage_does_not_merge_distinct_feature_names() {
        let candidate = cube();
        let mut original = source(candidate.insert_knot(1, r(1, 2), 1).unwrap());
        let index = original
            .boundary_regions
            .iter()
            .position(|f| f.region.axis == 0 && f.region.upper)
            .unwrap();
        let mut first = original.boundary_regions.remove(index);
        let mut second = first.clone();
        first.region.domain[0][1] = r(1, 2);
        second.region.domain[0][0] = r(1, 2);
        first.feature = "first feature".into();
        second.feature = "second feature".into();
        original.boundary_regions.extend([first, second]);
        let face = pieces(&candidate)
            .unwrap()
            .into_iter()
            .find(|f| f.region.axis == 0 && f.region.upper)
            .unwrap();
        assert!(inherit(
            &face,
            std::slice::from_ref(&candidate),
            &original,
            &source_pieces(&original).unwrap()
        )
        .unwrap_err()
        .contains("distinct source-design lineage"));
        for region in &mut original.boundary_regions {
            if region.region.axis == 0 && region.region.upper {
                region.feature = "shared feature".into();
            }
        }
        let inherited = inherit(
            &face,
            std::slice::from_ref(&candidate),
            &original,
            &source_pieces(&original).unwrap(),
        )
        .unwrap();
        assert_eq!(inherited.feature, "shared feature");
    }
}
