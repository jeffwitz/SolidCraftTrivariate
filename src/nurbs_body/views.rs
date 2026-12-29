//! Bounded conforming compatibility views; canonical parents are never edited.
//!
//! The legacy shell/STEP writer consumes whole Bezier sides. Knot propagation
//! here is an export implementation detail, not a persistent body operation.
//! Closure is not a certificate of global injectivity or material coverage.

use super::{codec, DesignBoundaryRegion, NurbsBody, TensorBody};
use crate::exact::vector::Coefficient;
use crate::{
    boundary_shell::{shell_from_faces, BoundaryShell},
    bracket::BracketBlock,
    bracket_json,
    constraint_system::Ratio,
    exact::{
        bezier,
        spline::SplineError,
        spline_tensor::map_axis,
        vector::{encode_at_origin, IntegralOrigins, NetError},
    },
    incidence::{enumerate_faces, BlockSide, Orientation},
    json::{object, Json},
    nurbs_interface::{BoundaryRegion, VolumeInterface},
    nurbs_volume::BezierCellView,
};
use num_rational::BigRational as Q;
use num_traits::{One, ToPrimitive, Zero};
use std::collections::{BTreeMap, BTreeSet, VecDeque};

const DEFAULT_CELL_BUDGET: usize = 4_096;
const SHELL_METHOD: &str = "temporary_native_parent_boundary";
type Result<T> = std::result::Result<T, String>;
type Grid = Vec<[BTreeSet<Q>; 3]>;

fn q(value: Ratio) -> Q {
    Q::new(value.numerator().into(), value.denominator().into())
}

fn ratio(value: &Q) -> Result<Ratio> {
    let n = value.numer().to_i128().ok_or("view parameter overflow")?;
    let d = value.denom().to_i128().ok_or("view parameter overflow")?;
    Ratio::new(n, d).map_err(str::to_owned)
}

fn tangents(normal: usize) -> [usize; 2] {
    match normal {
        0 => [1, 2],
        1 => [0, 2],
        _ => [0, 1],
    }
}

fn contains(outer: [Ratio; 2], inner: [Ratio; 2]) -> bool {
    q(outer[0]) <= q(inner[0]) && q(inner[1]) <= q(outer[1])
}

fn reversed(orientation: Orientation, axis: usize) -> bool {
    if axis == 0 {
        orientation.flip_first
    } else {
        orientation.flip_second
    }
}

/// Input/output indices are local tangent axes, not physical coordinates.
pub(crate) fn transport(
    link: &VolumeInterface,
    first_to_second: bool,
    input: usize,
    value: &Q,
) -> Option<(usize, Q)> {
    let output = if link.orientation.swap {
        1 - input
    } else {
        input
    };
    let canonical = if first_to_second { input } else { output };
    let (from, to) = if first_to_second {
        (&link.first.domain[input], &link.second.domain[output])
    } else {
        (&link.second.domain[input], &link.first.domain[output])
    };
    let [a, b] = from.map(q);
    if value < &a || value > &b {
        return None;
    }
    let mut parameter = (value - &a) / (&b - &a);
    if reversed(link.orientation, canonical) {
        parameter = Q::one() - parameter;
    }
    Some((output, q(to[0]) + parameter * (q(to[1]) - q(to[0]))))
}

fn cell_count(grid: &Grid, budget: usize) -> Result<usize> {
    let count = grid
        .iter()
        .try_fold(0usize, |total, parent| {
            let cells = parent
                .iter()
                .try_fold(1usize, |n, axis| n.checked_mul(axis.len() - 1))?;
            total.checked_add(cells)
        })
        .ok_or("temporary conforming view cell count overflow")?;
    if count > budget {
        return Err(format!("temporary conforming view cell budget exceeded ({budget}): at least {count} cells required"));
    }
    Ok(count)
}

fn close_grid<C>(body: &TensorBody<C>, budget: usize) -> Result<Grid> {
    let index: BTreeMap<_, _> = body
        .parents
        .iter()
        .enumerate()
        .map(|(i, parent)| (parent.id.as_str(), i))
        .collect();
    let mut grid: Grid = body
        .parents
        .iter()
        .map(|parent| {
            std::array::from_fn(|axis| parent.knots[axis].iter().copied().map(q).collect())
        })
        .collect();
    let regions = body.boundary_regions.iter().map(|face| &face.region).chain(
        body.interfaces
            .iter()
            .flat_map(|link| [&link.first, &link.second]),
    );
    for region in regions {
        let parent = index[region.parent_id.as_str()];
        for (local, axis) in tangents(region.axis).into_iter().enumerate() {
            grid[parent][axis].extend(region.domain[local].map(q));
        }
    }
    let mut count = cell_count(&grid, budget)?;
    // Propagate each newly introduced coordinate once through its incident
    // rectangles. A small rational interval is never merged with a neighbour.
    let mut routes = vec![[Vec::new(), Vec::new(), Vec::new()]; grid.len()];
    for link in &body.interfaces {
        for forward in [true, false] {
            let (from, to) = if forward {
                (&link.first, &link.second)
            } else {
                (&link.second, &link.first)
            };
            for (local, axis) in tangents(from.axis).into_iter().enumerate() {
                routes[index[from.parent_id.as_str()]][axis].push((
                    link,
                    forward,
                    local,
                    index[to.parent_id.as_str()],
                    to.axis,
                ));
            }
        }
    }
    let mut pending = VecDeque::new();
    for (p, axes) in grid.iter().enumerate() {
        for (axis, values) in axes.iter().enumerate() {
            pending.extend(values.iter().cloned().map(|value| (p, axis, value)));
        }
    }
    while let Some((parent, axis, cut)) = pending.pop_front() {
        for &(link, forward, local, target_parent, normal) in &routes[parent][axis] {
            let Some((target, value)) = transport(link, forward, local, &cut) else {
                continue;
            };
            let target_axis = tangents(normal)[target];
            if grid[target_parent][target_axis].contains(&value) {
                continue;
            }
            let name = &body.parents[target_parent].id;
            ratio(&value).map_err(|e| format!("{e} on parent {name} axis {target_axis}"))?;
            let [u, v] = tangents(target_axis);
            let added = (grid[target_parent][u].len() - 1) * (grid[target_parent][v].len() - 1);
            count = count
                .checked_add(added)
                .ok_or("temporary conforming view cell count overflow")?;
            if count > budget {
                return Err(format!("temporary conforming view cell budget exceeded ({budget}): at least {count} cells required on propagation to parent {name} axis {target_axis}"));
            }
            grid[target_parent][target_axis].insert(value.clone());
            pending.push_back((target_parent, target_axis, value));
        }
    }
    Ok(grid)
}

enum ViewError {
    Geometry(String),
    Coefficient(NetError),
}

impl From<String> for ViewError {
    fn from(error: String) -> Self {
        Self::Geometry(error)
    }
}

impl From<ViewError> for String {
    fn from(error: ViewError) -> Self {
        match error {
            ViewError::Geometry(e) => e,
            ViewError::Coefficient(e) => {
                format!("temporary cell coefficient encoding: {}", e.message())
            }
        }
    }
}

type ViewResult<T> = std::result::Result<T, ViewError>;

fn extract<T, C: Coefficient>(
    body: &TensorBody<C>,
    grid: Grid,
    mut make: impl FnMut(&BezierCellView<C>, [[Q; 2]; 3], [usize; 3]) -> ViewResult<T>,
) -> ViewResult<Vec<T>> {
    let mut cells = Vec::new();
    for (source, coordinates) in body.parents.iter().zip(grid) {
        let expected = coordinates
            .iter()
            .map(|axis| axis.len() - 1)
            .product::<usize>();
        let cuts = coordinates.map(|axis| axis.into_iter().collect::<Vec<_>>());
        let mut descendants = Vec::new();
        for cell in source
            .extract_bezier()
            .map_err(|e| format!("source extraction: {e:?}"))?
        {
            let spans: [Vec<_>; 3] = std::array::from_fn(|axis| {
                let [lo, hi] = cell.domain[axis].map(q);
                cuts[axis]
                    .windows(2)
                    .enumerate()
                    .filter(|(_, pair)| pair[0] >= lo && pair[1] <= hi)
                    .map(|(index, pair)| (index, [pair[0].clone(), pair[1].clone()]))
                    .collect()
            });
            for (i, u) in &spans[0] {
                for (j, v) in &spans[1] {
                    for (k, w) in &spans[2] {
                        let index = [*i, *j, *k];
                        descendants.push((
                            index,
                            make(&cell, [u.clone(), v.clone(), w.clone()], index)?,
                        ));
                    }
                }
            }
        }
        if descendants.len() != expected {
            return Err(ViewError::Geometry(
                "temporary restrictions do not cover the parent grid".into(),
            ));
        }
        descendants.sort_by_key(|(index, _)| *index);
        cells.extend(descendants.into_iter().map(|(_, cell)| cell));
    }
    Ok(cells)
}

fn stored_domain(domain: &[[Q; 2]; 3]) -> Result<[[Ratio; 2]; 3]> {
    let mut stored_domain = [[Ratio::zero(); 2]; 3];
    for axis in 0..3 {
        for end in 0..2 {
            stored_domain[axis][end] = ratio(&domain[axis][end])?;
        }
    }
    Ok(stored_domain)
}

/// A separate positive homogeneous gauge is selected for each final view.
/// Encoding an entire refined parent first would impose an unnecessary LCM
/// across unrelated spans and can overflow even when all views fit in i64.
fn restrict_view(
    source: &BezierCellView,
    domain: [[Q; 2]; 3],
    index: [usize; 3],
) -> ViewResult<BezierCellView> {
    restrict_in_frame(source, domain, index, [0; 3])
}

fn restrict_in_frame(
    source: &BezierCellView,
    domain: [[Q; 2]; 3],
    index: [usize; 3],
    origin: [i64; 3],
) -> ViewResult<BezierCellView> {
    let stored_domain = stored_domain(&domain)?;
    let net = restricted_controls(source, &domain)?;
    let controls = encode_at_origin(&net, origin).map_err(ViewError::Coefficient)?;
    Ok(BezierCellView {
        parent_id: source.parent_id.clone(),
        domain: stored_domain,
        block: BracketBlock {
            id: format!(
                "{}::bezier:{}:{}:{}",
                source.parent_id, index[0], index[1], index[2]
            ),
            degrees: source.block.degrees,
            controls,
        },
    })
}

/// Preserve rational controls until the layer planner has classified every turn.
pub(crate) fn layer_cells<C: Coefficient>(
    body: &TensorBody<C>,
    budget: usize,
) -> Result<Vec<BezierCellView<Q>>> {
    body.validate_structure()?;
    body.validate_interface_orientation()?;
    extract(body, close_grid(body, budget)?, |source, domain, _| {
        Ok(BezierCellView {
            parent_id: source.parent_id.clone(),
            domain: stored_domain(&domain)?,
            block: crate::bracket::BezierBlock {
                id: source.block.id.clone(),
                degrees: source.block.degrees,
                controls: restricted_controls(source, &domain)?,
            },
        })
    })
    .map_err(String::from)
}

/// Exact restriction before choosing any gauge for integer persistence.
pub(crate) fn restricted_controls<C: Coefficient>(
    source: &BezierCellView<C>,
    domain: &[[Q; 2]; 3],
) -> Result<Vec<[Q; 4]>> {
    let mut shape = source.block.degrees.map(|degree| degree + 1);
    let mut net = source
        .block
        .controls
        .iter()
        .map(|h| h.clone().map(|n| Q::from_integer(n.into())))
        .collect::<Vec<_>>();

    for axis in 0..3 {
        if domain[axis] != source.domain[axis].map(q) {
            let [lo, hi] = source.domain[axis].map(q);
            let parameters = domain[axis].each_ref().map(|t| (t - &lo) / (&hi - &lo));
            (shape, net) = map_axis(shape, &net, axis, |line| {
                bezier::restrict(line, &parameters[0], &parameters[1])
                    .map_err(|_| SplineError::OutsideDomain)
            })
            .map_err(|e| format!("temporary cell restriction: {e:?}"))?;
        }
    }
    Ok(net)
}

#[derive(Clone, Copy, PartialEq, Eq)]
enum Owner {
    Interior,
    Design(usize),
    Interface(usize, bool),
}

fn on_parent_side(cell: &BezierCellView, side: &BlockSide, body: &NurbsBody) -> Result<bool> {
    let parent = body.parent(&cell.parent_id)?;
    let domain = parent
        .domain()
        .map_err(|e| format!("parent domain: {e:?}"))?;
    let end = usize::from(side.upper);
    Ok(cell.domain[side.axis][end] == domain[side.axis][end])
}

fn within(cell: &BezierCellView, side: &BlockSide, region: &BoundaryRegion) -> bool {
    cell.parent_id == region.parent_id
        && side.axis == region.axis
        && side.upper == region.upper
        && tangents(side.axis)
            .into_iter()
            .enumerate()
            .all(|(local, axis)| contains(region.domain[local], cell.domain[axis]))
}

fn owners(body: &NurbsBody, cells: &[BezierCellView]) -> Result<BTreeMap<BlockSide, Owner>> {
    let mut owners = BTreeMap::new();
    for cell in cells {
        for axis in 0..3 {
            for upper in [false, true] {
                let side = BlockSide {
                    block: cell.block.id.clone(),
                    axis,
                    upper,
                };
                let owner = if !on_parent_side(cell, &side, body)? {
                    Owner::Interior
                } else {
                    let design =
                        body.boundary_regions
                            .iter()
                            .enumerate()
                            .filter_map(|(i, face)| {
                                within(cell, &side, &face.region).then_some(Owner::Design(i))
                            });
                    let side_ref = &side;
                    let links = body.interfaces.iter().enumerate().flat_map(|(i, link)| {
                        [(true, &link.first), (false, &link.second)]
                            .into_iter()
                            .filter_map(move |(first, region)| {
                                within(cell, side_ref, region).then_some(Owner::Interface(i, first))
                            })
                    });
                    let candidates: Vec<_> = design.chain(links).collect();
                    let [owner] = candidates.as_slice() else {
                        return Err(
                            "temporary side has missing or ambiguous parent-region ownership"
                                .into(),
                        );
                    };
                    *owner
                };
                if owners.insert(side, owner).is_some() {
                    return Err("duplicate temporary cell identity".into());
                }
            }
        }
    }
    Ok(owners)
}

fn adjacent(a: &BezierCellView, sa: &BlockSide, b: &BezierCellView, sb: &BlockSide) -> bool {
    a.parent_id == b.parent_id
        && sa.axis == sb.axis
        && sa.upper != sb.upper
        && a.domain[sa.axis][usize::from(sa.upper)] == b.domain[sb.axis][usize::from(sb.upper)]
        && tangents(sa.axis)
            .into_iter()
            .all(|axis| a.domain[axis] == b.domain[axis])
}

fn linked_domains(link: &VolumeInterface, a: &BezierCellView, b: &BezierCellView) -> bool {
    tangents(link.first.axis)
        .into_iter()
        .enumerate()
        .all(|(local, axis)| {
            let mapped: Option<Vec<_>> = a.domain[axis]
                .map(q)
                .iter()
                .map(|value| transport(link, true, local, value))
                .collect();
            let Some(mut mapped) = mapped else {
                return false;
            };
            mapped.sort_by(|a, b| a.1.cmp(&b.1));
            let target = tangents(link.second.axis)[mapped[0].0];
            mapped[0].1 == q(b.domain[target][0]) && mapped[1].1 == q(b.domain[target][1])
        })
}

fn verify_incidence(
    body: &NurbsBody,
    cells: &[BezierCellView],
    owners: &BTreeMap<BlockSide, Owner>,
    incidence: &crate::incidence::Incidence,
) -> Result<()> {
    if !incidence.collapsed.is_empty() {
        return Err("temporary view requires declared collapsed-region support".into());
    }
    let expected: BTreeSet<_> = owners
        .iter()
        .filter_map(|(side, owner)| matches!(owner, Owner::Design(_)).then_some(side))
        .collect();
    if expected != incidence.exterior.iter().collect() {
        return Err("legacy incidence does not realize the declared parent boundary".into());
    }
    let index: BTreeMap<_, _> = cells
        .iter()
        .map(|cell| (cell.block.id.as_str(), cell))
        .collect();
    for pair in &incidence.interfaces {
        let a = index[pair.first.block.as_str()];
        let b = index[pair.second.block.as_str()];
        let allowed = match (owners[&pair.first], owners[&pair.second]) {
            (Owner::Interior, Owner::Interior) => adjacent(a, &pair.first, b, &pair.second),
            (Owner::Interface(i, first), Owner::Interface(j, second))
                if i == j && first != second =>
            {
                if first {
                    linked_domains(&body.interfaces[i], a, b)
                } else {
                    linked_domains(&body.interfaces[i], b, a)
                }
            }
            _ => false,
        };
        if !allowed {
            return Err("temporary cells have an undeclared parameter-side contact".into());
        }
    }
    Ok(())
}

fn actual_region(cell: &BezierCellView, side: &BlockSide) -> BoundaryRegion {
    BoundaryRegion {
        parent_id: cell.parent_id.clone(),
        axis: side.axis,
        upper: side.upper,
        domain: tangents(side.axis).map(|axis| cell.domain[axis]),
    }
}

fn face_json(
    body: &NurbsBody,
    cells: &[BezierCellView],
    cell: &BezierCellView,
    side: &BlockSide,
    source: &DesignBoundaryRegion,
) -> Result<Json> {
    let Json::Object(mut metadata) = source.metadata.clone() else {
        return Err("design-region metadata must be an object".into());
    };
    if ["block", "side", "feature", "lineage", "parent_region"]
        .iter()
        .any(|key| metadata.contains_key(*key))
    {
        return Err("design-region metadata contains a reserved view field".into());
    }
    let region = actual_region(cell, side);
    if let Some(domain) = metadata.get("source_domain").cloned() {
        let axis = metadata
            .get("source_parameter_axis")
            .map(Json::number::<usize>)
            .transpose()?;
        metadata.insert(
            "source_domain".into(),
            restrict_source_domain(body, cells, source, &region, axis, domain)?,
        );
    }
    metadata.insert("block".into(), codec::text(&side.block));
    metadata.insert(
        "side".into(),
        codec::text(format!(
            "{}{}",
            ["u", "v", "w"][side.axis],
            u8::from(side.upper)
        )),
    );
    metadata.insert("feature".into(), codec::text(&source.feature));
    metadata.insert("lineage".into(), source.lineage.clone());
    metadata.insert("parent_region".into(), codec::region_json(&region));
    Ok(Json::Object(metadata))
}

fn raw_view(body: &NurbsBody, budget: usize) -> Result<Json> {
    cell_view(body, body.exact_conforming_cells(budget)?)
}

fn cell_view(body: &NurbsBody, cells: Vec<BezierCellView>) -> Result<Json> {
    let blocks = cells
        .iter()
        .map(|cell| cell.block.clone())
        .collect::<Vec<_>>();
    let incidence = enumerate_faces(&blocks).map_err(|e| format!("legacy view incidence: {e}"))?;
    let owners = owners(body, &cells)?;
    verify_incidence(body, &cells, &owners, &incidence)?;
    let index: BTreeMap<_, _> = cells
        .iter()
        .map(|cell| (cell.block.id.as_str(), cell))
        .collect();
    let faces = incidence
        .exterior
        .iter()
        .map(|side| {
            let Owner::Design(i) = owners[side] else {
                unreachable!("verified exterior ownership")
            };
            face_json(
                body,
                &cells,
                index[side.block.as_str()],
                side,
                &body.boundary_regions[i],
            )
        })
        .collect::<Result<Vec<_>>>()?;
    Ok(object([
        ("blocks", bracket_json::encode_blocks(blocks)),
        ("topology", bracket_json::topology(&incidence)),
        ("design_faces", Json::Array(faces)),
        (
            "parent_cells",
            codec::array(&cells, |cell| {
                object([
                    ("block", codec::text(&cell.block.id)),
                    ("parent", codec::text(&cell.parent_id)),
                    (
                        "domain",
                        codec::array(cell.domain, |interval| codec::array(interval, codec::ratio)),
                    ),
                ])
            }),
        ),
    ]))
}

impl NurbsBody {
    /// Predict the temporary span counts per parent and parametric axis.
    /// Uses the same exact closure and limit as extraction without encoding any
    /// control nets. A successful plan alone does not certify geometric traces.
    pub fn conforming_partition_shape(
        &self,
        budget: usize,
    ) -> Result<BTreeMap<String, [usize; 3]>> {
        self.validate_structure()?;
        let grid = close_grid(self, budget)?;
        Ok(self
            .parents
            .iter()
            .zip(grid)
            .map(|(parent, axes)| (parent.id.clone(), axes.map(|axis| axis.len() - 1)))
            .collect())
    }

    /// Exact temporary tensor cells, including propagated partial interface
    /// and exterior bounds, retaining each persistent parent's parameter domain.
    pub(crate) fn exact_conforming_cells(&self, budget: usize) -> Result<Vec<BezierCellView>> {
        self.world_cells(budget).map_err(String::from)
    }

    fn world_cells(&self, budget: usize) -> ViewResult<Vec<BezierCellView>> {
        self.validate_structure().map_err(str::to_owned)?;
        extract(self, close_grid(self, budget)?, restrict_view)
    }

    /// Keep a certified source span and an exact target interval when a
    /// conforming restriction cannot be stored as an integer control net.
    pub(crate) fn analysis_spans(
        &self,
        budget: usize,
    ) -> Result<Vec<(BezierCellView, [[Ratio; 2]; 3])>> {
        self.validate_structure()?;
        extract(self, close_grid(self, budget)?, |cell, domain, index| {
            let bounds = stored_domain(&domain)?;
            match restrict_view(cell, domain, index) {
                Ok(view) => Ok((view, bounds)),
                Err(ViewError::Coefficient(NetError::Overflow)) => Ok((cell.clone(), bounds)),
                Err(e) => Err(e),
            }
        })
        .map_err(String::from)
    }

    /// Builds and checks one closed exterior shell from temporary cell views.
    /// Multi-component/void classification and unsupported legacy trace degrees
    /// or gauges are explicit adapter refusals, not invalidation of the body.
    pub fn conforming_view(&self) -> Result<Json> {
        self.conforming_view_with_budget(DEFAULT_CELL_BUDGET)
    }

    pub fn conforming_view_with_budget(&self, max_cells: usize) -> Result<Json> {
        let view = raw_view(self, max_cells)?;
        checked_shell(&view)?;
        Ok(view)
    }

    /// The closed shell and the exact parent-region provenance of its patches.
    pub(crate) fn boundary_view(&self) -> Result<(BoundaryShell, Json)> {
        let view = raw_view(self, DEFAULT_CELL_BUDGET)?;
        Ok((checked_shell(&view)?, view))
    }

    // A fitted crossing carries two independent pocket operations on
    // incident full faces of one parent. One of the walls occupies a
    // local axial end; in an ordinary layered section both are lateral.
    // Partial interfaces or an inserted knot alone are not authorization
    // to merge distinct design regions (even of the same sketch entity).
    fn has_crossed_walls(&self) -> bool {
        let mut walls = BTreeMap::new();
        for face in &self.boundary_regions {
            let field = |key| face.lineage.field(key).and_then(Json::text).ok();
            let (Some("pocket_wall"), Some(op), Some(edge)) = (
                field("role"),
                field("operation_id"),
                field("sketch_entity_id"),
            ) else {
                continue;
            };
            if op.is_empty() || edge.is_empty() {
                continue;
            }
            let r = &face.region;
            let Some(full) = self
                .parent(&r.parent_id)
                .ok()
                .and_then(|p| BoundaryRegion::whole(p, r.axis, r.upper).ok())
            else {
                continue;
            };
            if r.domain != full.domain {
                continue;
            }
            let sides = walls.entry(&r.parent_id).or_insert_with(Vec::new);
            let axial = r.axis == 2;
            if sides
                .iter()
                .any(|&(end, owner)| end != axial && owner != op)
            {
                return true;
            }
            sides.push((axial, op));
        }
        false
    }

    // Keep the existing transport on whole-face sections. Their stored
    // presentation is also their selection/identity contract.
    fn has_fitted_sides(&self) -> bool {
        self.embedded_edges.is_empty()
            && self.has_crossed_walls()
            && self.interfaces.iter().any(|link| {
                [&link.first, &link.second].into_iter().any(|side| {
                    self.parent(&side.parent_id)
                        .ok()
                        .and_then(|p| BoundaryRegion::whole(p, side.axis, side.upper).ok())
                        .is_some_and(|full| full.domain != side.domain)
                })
            })
            && self.parents.iter().any(|p| {
                p.degrees
                    .iter()
                    .enumerate()
                    .any(|(i, &d)| d > 1 && p.shape[i] > d + 1)
                    && p.controls.iter().all(|h| h[3] == p.controls[0][3])
            })
    }

    /// Present directly from design regions. Polynomial multispan sides
    /// retain a common edge across fitting knots and compatible strip seams.
    /// Embedded folds retain the original split-edge path.
    pub fn export_step_split_edges(&self) -> Result<String> {
        let (shell, planes, _) = self.split_edge_presentation().map_err(str::to_owned)?;
        self.write_split_edge_presentation(shell, planes)
    }

    pub(crate) fn write_split_edge_presentation(
        &self,
        shell: BoundaryShell,
        planes: BTreeMap<usize, crate::host_planar_faces::PlanePresentation>,
    ) -> Result<String> {
        if self.has_fitted_sides() {
            return crate::step_boundary::write_native_rims(shell, planes).map_err(str::to_owned);
        }
        crate::step_boundary::write_presentation(&shell, false, 0, &planes)
            .map_err(|e| format!("split-edge STEP export: {e}"))
    }

    /// Design boundary region (index in `boundary_regions`) of every face of
    /// `export_step_split_edges`, in STEP face order (the host's face
    /// ordinals of the import); a merged cap face reports the region of its
    /// first member (all members share the design feature and its role).
    pub fn split_edge_face_regions(&self) -> std::result::Result<Vec<usize>, &'static str> {
        Ok(self.split_edge_presentation()?.2)
    }

    /// The exported shell, its plane presentations and the region of each
    /// face.
    pub(crate) fn split_edge_presentation(
        &self,
    ) -> std::result::Result<
        (
            crate::boundary_shell::BoundaryShell,
            std::collections::BTreeMap<usize, crate::host_planar_faces::PlanePresentation>,
            Vec<usize>,
        ),
        &'static str,
    > {
        let (mut shell, mut regions) = self.split_edge_shell_regions()?;
        let fit = self.has_fitted_sides();
        if fit {
            super::ruled_skin::group(self, &mut shell, &mut regions);
        }
        plane_presentation(self, shell, regions, fit)
    }

    /// Exact stored boundary in world coordinates; parents remain byte-identical.
    pub fn export_step(&self) -> Result<String> {
        let (cells, origin) = match self.world_cells(DEFAULT_CELL_BUDGET) {
            Ok(cells) => (cells, [0; 3]),
            Err(ViewError::Coefficient(NetError::Overflow)) => {
                // No parent edit or change of shell: only the temporary
                // coefficient frame changes. Intersect all constraints before
                // narrowing any shifted net. Keep the same grid and budget.
                let grid = close_grid(self, DEFAULT_CELL_BUDGET)?;
                let mut possible = IntegralOrigins::new();
                extract(self, grid.clone(), |source, domain, _| {
                    possible
                        .include(&restricted_controls(source, &domain)?)
                        .map_err(ViewError::Coefficient)
                })?;
                let origin = possible.center();
                let cells = extract(self, grid, |s, d, i| restrict_in_frame(s, d, i, origin))?;
                (cells, origin)
            }
            Err(e) => return Err(e.into()),
        };
        let view = cell_view(self, cells)?;
        crate::step_boundary::write_local_shell(checked_shell(&view)?, origin)
            .map_err(|e| format!("temporary parent STEP export: {e}"))
    }
}

fn checked_shell(view: &Json) -> Result<BoundaryShell> {
    shell_from_faces(view, &Json::Null, SHELL_METHOD)
        .map_err(|e| format!("temporary parent boundary shell: {e}"))
}

/// Proves an affine translation direction by polynomial rational identity,
/// including nonconstant gauges. Returned velocity uses parent coordinates.
fn extrusion_velocity(
    cell: &BezierCellView,
    side: &BlockSide,
    local_axis: usize,
) -> Result<Option<[Q; 3]>> {
    let axes = tangents(side.axis);
    let p = axes.map(|axis| cell.block.degrees[axis]);
    let shape = cell.block.degrees.map(|degree| degree + 1);
    let at = |i: usize, j: usize| {
        let mut coordinates = [0; 3];
        coordinates[side.axis] = usize::from(side.upper) * cell.block.degrees[side.axis];
        coordinates[axes[0]] = i;
        coordinates[axes[1]] = j;
        cell.block.controls[crate::exact::spline_tensor::index(shape, coordinates)]
            .map(|v| Q::from_integer(v.into()))
    };
    let start = at(0, 0);
    let end = if local_axis == 0 {
        at(p[0], 0)
    } else {
        at(0, p[1])
    };
    let delta: [Q; 3] = std::array::from_fn(|c| &end[c] / &end[3] - &start[c] / &start[3]);
    if delta.iter().all(Q::is_zero) {
        return Ok(None);
    }
    let mut model_p = p;
    model_p[local_axis] = 1;
    let mut model = Vec::new();
    for i in 0..=model_p[0] {
        for j in 0..=model_p[1] {
            let mut h = if local_axis == 0 { at(0, j) } else { at(i, 0) };
            let upper = if local_axis == 0 { i == 1 } else { j == 1 };
            if upper {
                for c in 0..3 {
                    h[c] += &delta[c] * h[3].clone();
                }
            }
            model.push(h);
        }
    }
    let mut source = Vec::new();
    for i in 0..=p[0] {
        for j in 0..=p[1] {
            source.push(at(i, j));
        }
    }
    if !crate::exact::projective::rational_tensor_equal(
        [p[0], p[1], 0],
        &source,
        [model_p[0], model_p[1], 0],
        &model,
    )? {
        return Ok(None);
    }
    let interval = cell.domain[axes[local_axis]].map(q);
    Ok(Some(delta.map(|v| v / (&interval[1] - &interval[0]))))
}

/// A straight side of a section extrusion may translate along both face
/// parameters. The two complete cap sides of its originating operation
/// identify the extrusion coordinate even in that affine case.
fn lateral_source_axis(
    body: &NurbsBody,
    region: &BoundaryRegion,
    parent_domain: [[Ratio; 2]; 3],
) -> Option<usize> {
    let source = body.boundary_regions.iter().find(|f| f.region == *region)?;
    let field = |key| source.lineage.field(key).ok()?.text().ok();
    if field("role")? != "lateral" {
        return None;
    }
    let entity = source
        .metadata
        .field("source_domain")
        .ok()?
        .field("entity_id")
        .ok()?
        .text()
        .ok()?;
    if field("sketch_entity_id")? != entity {
        return None;
    }
    let operation = field("operation_id")?;
    let caps: Vec<_> = body
        .boundary_regions
        .iter()
        .filter(|f| {
            f.region.parent_id == region.parent_id
                && f.lineage.field("operation_id").and_then(Json::text) == Ok(operation)
                && matches!(
                    f.lineage.field("role").and_then(Json::text),
                    Ok("cap_start" | "cap_end")
                )
        })
        .collect();
    let [a, b] = caps.as_slice() else { return None };
    let axis = a.region.axis;
    if axis != b.region.axis || a.region.upper == b.region.upper {
        return None;
    }
    if a.lineage.field("role") == b.lineage.field("role")
        || axis == region.axis
        || caps
            .iter()
            .any(|f| f.region.domain != tangents(axis).map(|t| parent_domain[t]))
    {
        return None;
    }
    tangents(region.axis).into_iter().find(|&t| t != axis)
}

pub(super) fn infer_source_axis(
    body: &NurbsBody,
    cells: &[BezierCellView],
    region: &BoundaryRegion,
) -> Result<usize> {
    let parent_domain = body
        .parent(&region.parent_id)?
        .domain()
        .map_err(|e| format!("source parent domain: {e:?}"))?;
    let normal_end = parent_domain[region.axis][usize::from(region.upper)];
    let mut velocities: [Option<[Q; 3]>; 2] = [None, None];
    let mut affine = [true, true];
    let mut count = 0;
    for cell in cells
        .iter()
        .filter(|cell| cell.parent_id == region.parent_id)
    {
        let side = BlockSide {
            block: cell.block.id.clone(),
            axis: region.axis,
            upper: region.upper,
        };
        if !within(cell, &side, region) {
            continue;
        }
        // Only the extreme normal layer contributes to the boundary region.
        if cell.domain[region.axis][usize::from(region.upper)] != normal_end {
            continue;
        }
        count += 1;
        for local in 0..2 {
            let velocity = extrusion_velocity(cell, &side, local)?;
            if velocity.is_none()
                || velocities[local]
                    .as_ref()
                    .is_some_and(|v| Some(v) != velocity.as_ref())
            {
                affine[local] = false;
            }
            if velocities[local].is_none() {
                velocities[local] = velocity;
            }
        }
    }
    if count == 0 {
        return Err("missing source-region cells".into());
    }
    let local = match affine {
        [true, false] => 1,
        [false, true] => 0,
        [true, true] => {
            return lateral_source_axis(body, region, parent_domain)
                .ok_or_else(|| "ambiguous source-domain parameter axis".into())
        }
        _ => return Err("ambiguous source-domain parameter axis".into()),
    };
    Ok(tangents(region.axis)[local])
}

fn restrict_source_domain(
    body: &NurbsBody,
    cells: &[BezierCellView],
    source: &DesignBoundaryRegion,
    region: &BoundaryRegion,
    explicit_axis: Option<usize>,
    domain: Json,
) -> Result<Json> {
    let axes = tangents(region.axis);
    if explicit_axis.is_some_and(|axis| !axes.contains(&axis)) {
        return Err("source-domain parameter axis is not tangent to its region".into());
    }
    if region.domain == source.region.domain {
        return Ok(domain);
    }
    let axis = match explicit_axis {
        Some(axis) => axis,
        None => infer_source_axis(body, cells, &source.region)?,
    };
    let local = axes
        .iter()
        .position(|a| *a == axis)
        .ok_or("invalid source-domain axis")?;
    if region.domain[local] == source.region.domain[local] {
        return Ok(domain);
    }
    let [a, b] = source.region.domain[local].map(q);
    super::source_domain::compose(
        domain,
        region.domain[local].map(|t| (q(t) - &a) / (&b - &a)),
    )
    .map_err(str::to_owned)
}

fn plane_presentation<C: crate::boundary_shell::ShellControl>(
    body: &super::TensorBody<C>,
    mut shell: BoundaryShell<C>,
    regions: Vec<usize>,
    fit: bool,
) -> std::result::Result<
    (
        BoundaryShell<C>,
        std::collections::BTreeMap<usize, crate::host_planar_faces::PlanePresentation>,
        Vec<usize>,
    ),
    &'static str,
> {
    let owners: Vec<Option<String>> = regions
        .iter()
        .map(|&r| {
            let region = &body.boundary_regions[r];
            if region.region.axis == 2 {
                Some(region.feature.clone())
            } else if fit {
                Some(format!("{}:{}", region.feature, region.lineage))
            } else {
                None
            }
        })
        .collect();
    let (mut planes, kept) = crate::host_planar_faces::group_indexed(&mut shell, &owners)?;
    for (i, face) in shell.faces.iter_mut().enumerate() {
        if planes.contains_key(&i) {
            continue;
        }
        if let Some((axis, _, positive)) = crate::host_planar_faces::exact_axis_plane(face) {
            let outward = positive == face.same_sense;
            face.same_sense = true;
            planes.insert(
                i,
                crate::host_planar_faces::PlanePresentation {
                    normal: (axis, outward),
                    holes: Vec::new(),
                },
            );
        }
    }
    let regions = kept.into_iter().map(|i| regions[i]).collect();
    Ok((shell, planes, regions))
}

impl super::WideNurbsBody {
    /// Export the unmodified native split shell with cap grouping. Retain
    /// individual trim loops and replace single-span spherical supports only
    /// after a whole-net identity and an interior chart check.
    pub fn export_step_wide(&self) -> Result<String> {
        self.validate_structure().map_err(str::to_owned)?;
        self.validate_interface_orientation()
            .map_err(str::to_owned)?;
        if !self.embedded_edges.is_empty() {
            return Err("wide embedded shell unsupported".into());
        }
        let (shell, regions) = self.split_edge_shell_regions().map_err(str::to_owned)?;
        let (shell, planes, _) =
            plane_presentation(self, shell, regions, false).map_err(str::to_owned)?;
        crate::step_boundary::write_wide(&shell, &planes).map_err(str::to_owned)
    }
}
