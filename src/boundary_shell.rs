//! Exact boundary incidence and closed-shell components of certified whole-face blocks.
use crate::{bracket_json::decode_blocks, incidence::BlockSide, interchange::audit, json::Json};
use std::collections::{BTreeMap, BTreeSet};

use crate::exact::vector::Coefficient;
/// Exact shell operations need a lossless embedding into the vertex width.
pub trait ShellControl: Coefficient + Copy {
    fn wide(self) -> i128;
}
impl<C: Coefficient + Copy + Into<i128>> ShellControl for C {
    fn wide(self) -> i128 {
        self.into()
    }
}

#[derive(Debug)]
pub struct ShellEdge<C = i64> {
    pub vertices: [usize; 2],
    pub controls: Vec<[C; 4]>,
}
#[derive(Debug)]
pub struct ShellFace<C = i64> {
    pub feature: String,
    pub block: String,
    pub side: String,
    pub degrees: [usize; 2],
    pub controls: Vec<[C; 4]>,
    /// In exterior winding order; the boolean denotes traversal in edge direction.
    pub loop_edges: Vec<(usize, bool)>,
    /// Original tensor-side slot for each exterior coedge. Polar point sides
    /// are omitted from `loop_edges` but retained here as a side-number gap.
    pub loop_sides: Vec<usize>,
    pub same_sense: bool,
    /// Knot vectors of a multi-span face (`None`: one Bézier patch of
    /// `degrees`). Controls are row-major in the first parameter.
    pub knots: Option<[Vec<crate::constraint_system::Ratio>; 2]>,
}

impl<C> ShellFace<C> {
    /// Number of controls along each parameter.
    pub fn net_shape(&self) -> [usize; 2] {
        match &self.knots {
            None => [self.degrees[0] + 1, self.degrees[1] + 1],
            Some(k) => [
                k[0].len() - self.degrees[0] - 1,
                k[1].len() - self.degrees[1] - 1,
            ],
        }
    }
}
#[derive(Debug)]
pub struct BoundaryShell<C = i64> {
    pub vertices: Vec<[i128; 4]>,
    pub edges: Vec<ShellEdge<C>>,
    pub faces: Vec<ShellFace<C>>,
    /// Number of material exterior shells, preceding the void shells.
    pub exterior_count: usize,
    /// Face indices of each connected boundary component.
    pub components: Vec<Vec<usize>>,
}

fn vertex<C: ShellControl>(p: [C; 4]) -> Result<[i128; 4], &'static str> {
    let p = p.map(ShellControl::wide);
    crate::exact::normalize_homogeneous(&[p])?
        .into_iter()
        .next()
        .ok_or("empty homogeneous vertex")
}
pub(crate) fn intern_vertex<C: ShellControl>(
    p: [C; 4],
    vertices: &mut Vec<[i128; 4]>,
    vertex_index: &mut BTreeMap<[i128; 4], usize>,
) -> Result<usize, &'static str> {
    let key = vertex(p)?;
    if let Some(&index) = vertex_index.get(&key) {
        return Ok(index);
    }
    let index = vertices.len();
    vertices.push(key);
    vertex_index.insert(key, index);
    Ok(index)
}
pub(crate) fn canonical_edge<C: ShellControl>(
    points: &[[C; 4]],
    size: usize,
) -> Result<Vec<[i128; 4]>, &'static str> {
    if points.is_empty() || size == 0 {
        return Err("empty homogeneous edge");
    }
    let net: Vec<_> = points.iter().map(|p| p.map(ShellControl::wide)).collect();
    if net.len() >= size {
        return crate::exact::normalize_homogeneous(&net);
    }
    // Elevation may require wider intermediates even when the primitive
    // coefficients fit the shell. Remove the common gauge before storage.
    let rational = net
        .iter()
        .map(|p| p.map(|v| crate::exact::bezier::Q::from_integer(v.into())))
        .collect::<Vec<_>>();
    let elevated = crate::exact::bezier::elevate(&rational, size - 1)?;
    crate::exact::vector::encode_controls(&elevated, [0; 3])
        .map_err(|_| "elevated edge exceeds shell storage")
}

fn edge_is_point(points: &[[i64; 4]]) -> Result<bool, &'static str> {
    let normalized = crate::exact::normalize_homogeneous_points(
        &points.iter().map(|p| p.map(i128::from)).collect::<Vec<_>>(),
    )?;
    Ok(normalized.windows(2).all(|pair| pair[0] == pair[1]))
}

pub(crate) fn extract<C: Copy>(
    block: &crate::bracket::BezierBlock<C>,
    axis: usize,
    upper: bool,
) -> ([usize; 2], Vec<[C; 4]>) {
    let other = match axis {
        0 => [1, 2],
        1 => [0, 2],
        _ => [0, 1],
    };
    let degrees = other.map(|a| block.degrees[a]);
    let mut points = Vec::new();
    for i in 0..=degrees[0] {
        for j in 0..=degrees[1] {
            let mut q = [0; 3];
            q[axis] = usize::from(upper) * block.degrees[axis];
            q[other[0]] = i;
            q[other[1]] = j;
            points.push(
                block.controls
                    [(q[0] * (block.degrees[1] + 1) + q[1]) * (block.degrees[2] + 1) + q[2]],
            );
        }
    }
    (degrees, points)
}

pub(crate) fn reachable(start: usize, adjacent: &BTreeMap<usize, Vec<usize>>) -> BTreeSet<usize> {
    let mut visited = BTreeSet::new();
    let mut pending = vec![start];
    while let Some(v) = pending.pop() {
        if visited.insert(v) {
            pending.extend(&adjacent[&v]);
        }
    }
    visited
}

fn validate_boundary_vertex_link(link: &BTreeMap<usize, Vec<usize>>) -> Result<(), &'static str> {
    let seed = link
        .keys()
        .next()
        .copied()
        .ok_or("empty boundary vertex link")?;
    if link.values().any(|v| v.len() != 2) || reachable(seed, link).len() != link.len() {
        return Err("nonmanifold_boundary_vertex");
    }
    Ok(())
}

pub(crate) fn supports_source_method(method: &str) -> bool {
    matches!(
        method,
        "certified_face_profile_extrusion"
            | "certified_fixed_extrusion_partition"
            | "certified_ruled_similarity_sweep"
            | "certified_coaxial_feature_program"
            | "certified_circular_bend"
            | "certified_orthogonal_feature_program"
            | "certified_polygon_prism"
            | "certified_perforated_polygon_prism"
            | crate::rational_sector_json::METHOD
            | crate::counterbores_json::METHOD
            | crate::countersinks_json::METHOD
            | crate::sketch_layers_json::METHOD
            | crate::curved_sketch_audit::METHOD
            | crate::curved_skeleton::METHOD
            | crate::nurbs_multiloop_json::METHOD
            | crate::g2_cross_plate_json::METHOD
            | crate::g2_cross_plate_json::PRIMITIVE_METHOD
            | crate::g2_cross_plate_json::FACE_POCKET_METHOD
            | crate::nurbs_sketch_json::METHOD
            | crate::orthogonal_sketch_json::METHOD
            | crate::oblique_pockets_json::METHOD
            | "certified_box_cylinder_boolean_suite"
            | crate::box_cylinder_boolean_json::METHOD
            | crate::interval_bores_json::METHOD
            | crate::circular_polygon_json::METHOD
            | crate::nurbs_cross_json::METHOD
            | crate::nurbs_cross_json::BOUNDED_METHOD
            | crate::nurbs_cross_json::OVAL_METHOD
            | crate::face_profile_nurbs_input::METHOD
            | "replayed_audited_treated_block_complex"
    )
}

/// Load a canonically audited model and construct its exterior shell, proving
/// exact trace identity before identifying two curves with common endpoints.
pub fn boundary_shell(model: &Json) -> Result<BoundaryShell, &'static str> {
    let report = audit(model)?;
    let method = report.field("method")?.text()?;
    if !supports_source_method(method) && method != crate::affine_image::METHOD {
        return Err("unsupported_boundary_model_family");
    }
    shell_from_faces(model, &report, method)
}

/// Sew the exterior traces of a complex whose incidence was already validated.
pub(crate) fn shell_from_faces(
    model: &Json,
    report: &Json,
    method: &str,
) -> Result<BoundaryShell, &'static str> {
    shell_from_faces_impl(model, report, method, true)
}

/// Sew a supplied exterior inventory and verify its local manifold closure
/// without interpreting disconnected components as material or void shells.
pub(crate) fn shell_from_faces_unclassified(
    model: &Json,
    report: &Json,
    method: &str,
) -> Result<BoundaryShell, &'static str> {
    shell_from_faces_impl(model, report, method, false)
}

fn shell_from_faces_impl(
    model: &Json,
    report: &Json,
    method: &str,
    classify_components: bool,
) -> Result<BoundaryShell, &'static str> {
    let decoded_blocks = decode_blocks(model)?;
    let incidence = crate::incidence::enumerate_faces(&decoded_blocks)?;
    let collapsed_sides = incidence
        .collapsed
        .iter()
        .map(|face| face.side.clone())
        .collect::<BTreeSet<_>>();
    let blocks: BTreeMap<_, _> = decoded_blocks
        .into_iter()
        .map(|b| (b.id.clone(), b))
        .collect();
    let mut vertices = Vec::new();
    let mut vertex_index = BTreeMap::new();
    let mut edges: Vec<ShellEdge> = Vec::new();
    let mut edge_index = BTreeMap::new();
    let mut uses: Vec<Vec<(usize, bool)>> = Vec::new();
    let mut faces = Vec::new();
    let mut links = BTreeMap::<usize, BTreeMap<usize, Vec<usize>>>::new();
    for face in model.field("design_faces")?.items()? {
        let id = face.field("block")?.text()?;
        let side = face.field("side")?.text()?;
        let (axis, upper) = crate::bracket_json::decode_side_name(side)?;
        if collapsed_sides.contains(&BlockSide {
            block: id.to_owned(),
            axis,
            upper,
        }) {
            return Err("collapsed face cannot enter boundary shell inventory");
        }
        let (degrees, controls) =
            extract(blocks.get(id).ok_or("missing_boundary_block")?, axis, upper);
        let [p, q] = degrees;
        let at = |i, j| controls[i * (q + 1) + j];
        let mut ring: Vec<Vec<_>> = vec![
            (0..=p).map(|i| at(i, 0)).collect(),
            (0..=q).map(|j| at(p, j)).collect(),
            (0..=p).rev().map(|i| at(i, q)).collect(),
            (0..=q).rev().map(|j| at(0, j)).collect(),
        ];
        let same_sense = upper ^ (axis == 1);
        if !same_sense {
            ring.reverse();
            for curve in &mut ring {
                curve.reverse();
            }
        }
        let mut loop_edges = Vec::new();
        let mut loop_sides = Vec::new();
        let mut corners = Vec::new();
        for (side_slot, curve) in ring.into_iter().enumerate() {
            let endpoints = [
                intern_vertex(curve[0], &mut vertices, &mut vertex_index)?,
                intern_vertex(
                    *curve.last().ok_or("empty boundary edge")?,
                    &mut vertices,
                    &mut vertex_index,
                )?,
            ];
            let [a, b] = endpoints;
            if a == b {
                if !edge_is_point(&curve)? {
                    return Err("closed boundary edge is not a point");
                }
                continue;
            }
            if edge_is_point(&curve)? {
                return Err("point boundary edge has distinct endpoints");
            }
            let key = [a.min(b), a.max(b)];
            let e = *edge_index.entry(key).or_insert_with(|| {
                edges.push(ShellEdge {
                    vertices: endpoints,
                    controls: curve.clone(),
                });
                uses.push(vec![]);
                edges.len() - 1
            });
            let forward = edges[e].vertices == endpoints;
            let size = curve.len().max(edges[e].controls.len());
            let mut net = canonical_edge(&curve, size)?;
            if !forward {
                net.reverse();
            }
            if net != canonical_edge(&edges[e].controls, size)? {
                let primitive = |points: &[[i64; 4]]| {
                    crate::exact::projective::canonical_curve(
                        &points.iter().map(|p| p.map(i128::from)).collect::<Vec<_>>(),
                        size - 1,
                    )
                };
                let mut first = primitive(&curve)?;
                if !forward {
                    first.reverse();
                }
                if first != primitive(&edges[e].controls)? {
                    return Err("incompatible_boundary_edge_trace");
                }
            }
            uses[e].push((faces.len(), forward));
            corners.push(a);
            loop_edges.push((e, forward));
            loop_sides.push(side_slot);
        }
        if loop_edges.len() < 3
            || corners.len() != loop_edges.len()
            || loop_sides.len() != loop_edges.len()
        {
            return Err("invalid triangular boundary face");
        }
        for (j, v) in corners.into_iter().enumerate() {
            let a = loop_edges[(j + loop_edges.len() - 1) % loop_edges.len()].0;
            let b = loop_edges[j].0;
            let graph = links.entry(v).or_default();
            graph.entry(a).or_default().push(b);
            graph.entry(b).or_default().push(a);
        }
        faces.push(ShellFace {
            feature: face.field("feature")?.text()?.into(),
            block: id.into(),
            side: side.into(),
            degrees,
            controls,
            loop_edges,
            loop_sides,
            same_sense,
            knots: None,
        });
    }
    if faces.is_empty() {
        return Err("empty_boundary_shell");
    }
    let mut adjacent = BTreeMap::<usize, Vec<usize>>::new();
    for entries in uses {
        let [(a, first), (b, second)] = entries.as_slice() else {
            return Err("nonmanifold_boundary_edge");
        };
        if a == b || first == second {
            return Err("inconsistent_boundary_winding");
        }
        adjacent.entry(*a).or_default().push(*b);
        adjacent.entry(*b).or_default().push(*a);
    }
    let expected_voids = if matches!(
        method,
        crate::affine_image::METHOD
            | crate::counterbores_json::METHOD
            | crate::countersinks_json::METHOD
            | crate::sketch_layers_json::METHOD
            | crate::curved_sketch_audit::METHOD
            | crate::nurbs_multiloop_json::METHOD
            | crate::nurbs_sketch_json::METHOD
            | crate::orthogonal_sketch_json::METHOD
            | crate::interval_bores_json::METHOD
            | "certified_coaxial_feature_program"
            | "certified_circular_bend"
            | "certified_orthogonal_feature_program"
    ) {
        report.field("cavities")?.number::<usize>()?
    } else {
        0
    };
    let mut components = Vec::new();
    let mut pending: BTreeSet<_> = (0..faces.len()).collect();
    while let Some(&seed) = pending.first() {
        let connected = reachable(seed, &adjacent);
        for i in &connected {
            pending.remove(i);
        }
        components.push(connected.into_iter().collect::<Vec<_>>());
    }
    let exterior_count = if method == "certified_box_cylinder_boolean_suite" {
        report
            .field("face_connected_components")?
            .number::<usize>()?
    } else {
        1
    };
    if classify_components && components.len() != expected_voids + exterior_count {
        return Err("unexpected_boundary_shell_count");
    }
    if expected_voids > 0 {
        // A coaxial plate retains its x=10 wall. For a periodic bend the
        // outer section curve is certified by its independent section audit.
        let bend_anchor = if method == "certified_circular_bend" {
            match model.field("section")?.text()? {
                "full_annulus_v1" => Some("section_circle_r4"),
                "pierced_square_v1" => Some("section_x10"),
                _ => return Err("unexpected_bend_void"),
            }
        } else {
            None
        };
        let anchor_x = if method == "certified_orthogonal_feature_program" {
            i128::from(report.field("minimum_x_mm")?.number::<i32>()?)
        } else {
            10
        };
        // Design face order is checked against the source during affine audit.
        let source_anchor = if method == crate::affine_image::METHOD {
            let original = boundary_shell(model.field("source_model")?)?;
            Some(original.components[0][0])
        } else {
            None
        };
        let mut outer = components.iter().enumerate().filter(|(_, component)| {
            component.iter().any(|&f| {
                if let Some(anchor) = source_anchor {
                    return f == anchor;
                }
                if matches!(
                    method,
                    crate::interval_bores_json::METHOD
                        | crate::sketch_layers_json::METHOD
                        | crate::curved_sketch_audit::METHOD
                ) {
                    return faces[f].feature == "start";
                }
                if method == crate::nurbs_multiloop_json::METHOD {
                    return faces[f].feature == "stock:xmin";
                }
                if let Some(tag) = bend_anchor {
                    return faces[f].feature == tag;
                }
                faces[f]
                    .controls
                    .iter()
                    .all(|p| i128::from(p[0]) == anchor_x * i128::from(p[3]))
            })
        });
        let index = outer.next().ok_or("outer_shell_missing")?.0;
        if outer.next().is_some() {
            return Err("ambiguous_outer_shell");
        }
        components.swap(0, index);
    }
    for link in links.values() {
        validate_boundary_vertex_link(link)?;
    }
    Ok(BoundaryShell {
        vertices,
        edges,
        faces,
        components,
        exterior_count,
    })
}

#[cfg(test)]
mod collapsed_face_tests {
    use super::shell_from_faces_unclassified;
    use crate::{bracket::BracketBlock, incidence::enumerate_faces, json::parse};

    fn block(id: &str, point: impl Fn(i64, i64, i64) -> [i64; 4]) -> BracketBlock {
        let mut controls = Vec::new();
        for i in 0..=1 {
            for j in 0..=1 {
                for k in 0..=1 {
                    controls.push(point(i, j, k));
                }
            }
        }
        BracketBlock {
            id: id.into(),
            degrees: [1, 1, 1],
            controls,
        }
    }

    fn point(x: i64, y: i64, z: i64) -> [i64; 4] {
        [x, y, z, 1]
    }

    fn prepared_corner_with_neighbors() -> Vec<BracketBlock> {
        let t1 = block("t1", |i, j, k| match (i, j) {
            (0, _) => point(0, 0, 1 - k),
            (1, 0) => point(0, 2, 1 - k),
            _ => point(2, 2, 1 - k),
        });
        let t2 = block("t2", |i, j, k| match (i, j) {
            (0, _) => point(0, 0, 1 - k),
            (1, 0) => point(2, 2, 1 - k),
            _ => point(2, 0, 1 - k),
        });
        let neighbor_b = block("neighbor-b", |i, j, k| point(-2 * i, 2 * j, 1 - k));
        let neighbor_d = block("neighbor-d", |i, j, k| point(2 - 2 * i, -2 + 2 * j, 1 - k));
        vec![t1, t2, neighbor_b, neighbor_d]
    }

    fn model_with_exterior(blocks: &[BracketBlock]) -> crate::json::Json {
        let block_rows = blocks
            .iter()
            .map(|block| {
                let controls = block
                    .controls
                    .iter()
                    .map(|p| format!("[{},{},{},{}]", p[0], p[1], p[2], p[3]))
                    .collect::<Vec<_>>()
                    .join(",");
                format!(
                    "{{\"id\":\"{}\",\"degrees\":[1,1,1],\"controls\":[{}]}}",
                    block.id, controls
                )
            })
            .collect::<Vec<_>>()
            .join(",");
        let incidence = enumerate_faces(blocks).unwrap();
        let faces = incidence
            .exterior
            .iter()
            .map(|side| {
                let name = match (side.axis, side.upper) {
                    (0, false) => "u0",
                    (0, true) => "u1",
                    (1, false) => "v0",
                    (1, true) => "v1",
                    (2, false) => "w0",
                    _ => "w1",
                };
                format!(
                    "{{\"block\":\"{}\",\"side\":\"{}\",\"feature\":\"test\"}}",
                    side.block, name
                )
            })
            .collect::<Vec<_>>()
            .join(",");
        parse(&format!(
            "{{\"blocks\":[{}],\"design_faces\":[{}]}}",
            block_rows, faces
        ))
        .unwrap()
    }

    #[test]
    fn collapsed_t1_t2_faces_are_omitted_and_shell_edges_remain_nonzero() {
        let blocks = prepared_corner_with_neighbors();
        let incidence = enumerate_faces(&blocks).unwrap();
        assert_eq!(incidence.collapsed.len(), 2);
        assert_eq!(incidence.interfaces.len(), 3);
        assert_eq!(incidence.exterior.len(), 16);

        let model = model_with_exterior(&blocks);
        let shell = shell_from_faces_unclassified(&model, &parse("{}").unwrap(), "test").unwrap();
        assert_eq!(shell.faces.len(), incidence.exterior.len());
        assert!(shell
            .edges
            .iter()
            .all(|edge| edge.vertices[0] != edge.vertices[1]));
        assert_eq!(
            shell.vertices.len() as isize - shell.edges.len() as isize + shell.faces.len() as isize,
            2
        );
    }
}

#[cfg(test)]
mod tests {
    use super::validate_boundary_vertex_link;
    use std::collections::BTreeMap;

    #[test]
    fn empty_boundary_vertex_link_returns_error() {
        assert_eq!(
            validate_boundary_vertex_link(&BTreeMap::new()),
            Err("empty boundary vertex link")
        );
    }
}
