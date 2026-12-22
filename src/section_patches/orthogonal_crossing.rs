//! Complete-definition compiler for graph-bounded wells crossed by a blind cut.
//! Work in a right-handed frame: across the entry, inward, extrusion.
mod atlas;
use super::{geometry::affine, native, TransverseProfileRequest};
use crate::{
    curved_skeleton::{parse_section, profile_loop, Loop},
    exact::{bezier::Q, frame::PlanarFrame, graph, vector::dot3_q},
    json::Json,
    nurbs_body::NurbsBody,
};
use num_traits::{One, Zero};
use std::collections::{BTreeMap, BTreeSet};
type Result<T> = std::result::Result<T, &'static str>;
type Pair = [Q; 2];
const MAX_TILES: usize = 4096;

struct Edge {
    entity: String,
    span: usize,
    parameters: Pair,
    graph: Option<graph::Rail>,
}

/// Reference coordinates: longitudinal walls can be graphs, never chord approximations.
struct Rectangle {
    name: String,
    op: String,
    limits: [Pair; 2],
    // Indexed by constant reference coordinate and whether this is its high side.
    edges: BTreeMap<(usize, bool), Edge>,
}

// The sketch reader may multiply a straight edge by a positive gauge at
// loop closure. Test its rational parameterisation, not its stored degree.
fn read_rail(
    net: &[[Q; 3]],
    project: &impl Fn(Pair) -> Pair,
    k: usize,
    a: &Pair,
    b: &Pair,
) -> Result<Option<graph::Rail>> {
    if net.len() == 2 && net[0][2] == net[1][2] {
        return Ok(None);
    }
    let mut points = net
        .iter()
        .map(|h| {
            let xy = project(affine(h));
            [&xy[1 - k] * &h[2], &xy[k] * &h[2], h[2].clone()]
        })
        .collect::<Vec<_>>();
    let (lo, hi) = if a[1 - k] < b[1 - k] {
        (&a[1 - k], &b[1 - k])
    } else {
        points.reverse();
        (&b[1 - k], &a[1 - k])
    };
    let rail = graph::ordinate(points, lo, hi)?;
    if rail.iter().all(|[n, w]| *n == &a[k] * w) {
        Ok(None)
    } else if k == 1 {
        Ok(Some(rail))
    } else {
        Err("expected affine graph end segment")
    }
}

impl Rectangle {
    fn read(path: Loop, op: String, project: impl Fn(Pair) -> Pair) -> Result<Self> {
        let mut edges = BTreeMap::new();
        let mut limits = [[Q::zero(), Q::zero()], [Q::zero(), Q::zero()]];
        let mut ids = BTreeSet::new();
        let mut sides = vec![];
        for s in path.spans {
            if s.corner_profile || !ids.insert(s.entity_id.clone()) {
                return Err("expected one untreated span per original edge");
            }
            let first = &s.controls[0];
            let last = s.controls.last().unwrap();
            let (a, b) = (project(affine(first)), project(affine(last)));
            let k = (0..2)
                .find(|&k| a[k] == b[k] && a[1 - k] != b[1 - k])
                .ok_or("edge not aligned with the entry wall frame")?;
            let (span, mut parameters) = s
                .source
                .map_or((0, [Q::zero(), Q::one()]), |r| (r.span_index, r.interval));
            if a[1 - k] > b[1 - k] {
                parameters.reverse();
            }
            let graph = read_rail(&s.controls, &project, k, &a, &b)?;
            sides.push((
                k,
                a,
                Edge {
                    entity: s.entity_id,
                    span,
                    parameters,
                    graph,
                },
            ));
        }
        for (k, lim) in limits.iter_mut().enumerate() {
            let mut values = sides
                .iter()
                .map(|(_, a, _)| a[k].clone())
                .collect::<BTreeSet<_>>();
            if values.len() != 2 {
                return Err("expected rectangular extent");
            }
            *lim = [values.pop_first().unwrap(), values.pop_last().unwrap()];
        }
        for (k, a, edge) in sides {
            if edges.insert((k, a[k] == limits[k][1]), edge).is_some() {
                return Err("repeated rectangle side");
            }
        }
        if edges.len() != 4 {
            return Err("incomplete rectangle");
        }
        Ok(Self {
            name: path.recipe_id,
            op,
            limits,
            edges,
        })
    }
}

struct Design {
    basis: PlanarFrame,
    stock: Rectangle,
    wells: Vec<Rectangle>,
    side: Rectangle,
    floor: Q,
    height: Q,
}

fn inside(a: &Pair, b: &Pair) -> bool {
    b[0] < a[0] && a[1] < b[1]
}
fn separate(a: &Pair, b: &Pair) -> bool {
    a[1] < b[0] || b[1] < a[0]
}

impl Design {
    fn read(base: &Json, request: &TransverseProfileRequest) -> Result<Self> {
        request.validate()?;
        let f = &request.frame;
        if !f.normal[2].is_zero() {
            return Err("entry normal is not lateral");
        }
        let basis = PlanarFrame::new(
            std::array::from_fn(|_| Q::zero()),
            [-&f.normal[1], f.normal[0].clone(), Q::zero()],
            f.normal.clone().map(|v| -v),
        )?;
        let local = |[x, y]: Pair| {
            let p = [x, y, Q::zero()];
            [dot3_q(&p, &basis.first), dot3_q(&p, &basis.second)]
        };
        let section = parse_section(base)?;
        let stock = Rectangle::read(section.outer, section.base_operation_id, local)?;
        if stock.edges.values().any(|e| e.graph.is_some()) {
            return Err("expected rectangular stock with affine edges");
        }
        let entry = &stock.edges[&(1, false)].entity;
        if crate::edge_ops::request::design_face_name(&stock.op, "lateral", Some(entry))
            != request.entry_face_identity
            || dot3_q(&f.origin, &basis.second) != stock.limits[1][0]
        {
            return Err("entry identity, normal or plane mismatch");
        }
        let plane = PlanarFrame::new(f.origin.clone(), f.x_axis.clone(), f.y_axis.clone())?;
        let side = Rectangle::read(
            profile_loop(&request.profile)?,
            format!("{}-op", request.contour),
            |uv| {
                let p = plane.point(&uv);
                [dot3_q(&p, &basis.first), p[2].clone()]
            },
        )?;
        // Each disjoint through opening occupies at least one full column.
        if section.operations.len() > MAX_TILES / 3 {
            return Err("crossing arrangement exceeds construction budget");
        }
        let mut wells = vec![];
        let mut names = BTreeSet::from([stock.name.clone()]);
        if !names.insert(side.name.clone()) || stock.op == side.op {
            return Err("duplicate crossing identity");
        }
        for op in section.operations {
            if op.add
                || !op.z[0].is_zero()
                || op.z[1] != section.height
                || op.operation_id == side.op
                || !names.insert(op.contour.recipe_id.clone())
            {
                return Err("expected uniquely identified through removals");
            }
            wells.push(Rectangle::read(op.contour, op.operation_id, local)?);
        }
        let floor = &stock.limits[1][0] + &request.depth;
        let design = Self {
            basis,
            stock,
            wells,
            side,
            floor,
            height: section.height,
        };
        design.validate()?;
        Ok(design)
    }

    fn validate(&self) -> Result<()> {
        let [width, z] = &self.side.limits;
        let stock = &self.stock.limits;
        if self.wells.is_empty()
            || !inside(width, &stock[0])
            || z[0] <= Q::zero()
            || z[1] >= self.height
            || self.floor >= stock[1][1]
        {
            return Err("expected inset blind crossing");
        }
        for (i, w) in self.wells.iter().enumerate() {
            let [x, y] = &w.limits;
            if !inside(x, &stock[0])
                || !inside(y, &stock[1])
                || self.wells[..i]
                    .iter()
                    .any(|r| !separate(x, &r.limits[0]) && !separate(y, &r.limits[1]))
            {
                return Err("wells touch or leave stock");
            }
            if separate(width, x)
                || width.iter().any(|u| x.contains(u))
                || self.floor <= y[0]
                || self.floor == y[1]
            {
                return Err("expected proper crossing of every well");
            }
            if inside(width, x) && self.floor < y[1] {
                return Err("missing blind floor");
            }
        }
        Ok(())
    }
}

pub(super) fn compile(base: &Json, request: &TransverseProfileRequest) -> Result<NurbsBody> {
    atlas::build(&Design::read(base, request)?)
}
