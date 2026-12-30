//! Complete conflicting end conditions with shared, finite-width
//! collars. Incidence is local to an audited sharp cell, independent
//! of the history that produced it. All added cells remain transient.
use super::*;
use crate::{exact::spline_tensor, nurbs_volume::WideNurbsVolume};
mod lift;
mod plan;
mod signed;
mod split;
use plan::Closure;

#[derive(Clone, Copy, PartialOrd, Ord, PartialEq, Eq)]
enum Lift {
    Plane,
    Arc([usize; 2], Option<usize>),
    Sphere([usize; 3]),
}

#[derive(PartialOrd, Ord, PartialEq, Eq)]
struct Piece {
    q: [Point3; 8],
    lift: Lift,
}

struct Rail {
    axes: [usize; 2],
    edge: Edge,
    region: usize,
}

#[derive(Clone)]
struct Station {
    start: Q,
    width: Q,
    side: Option<usize>,
    // Boundary ownership of q=0 and q=1 in the original cell.
    boundary: [Option<usize>; 2],
}

fn stations(len: &Q, r: &Q, [low, high]: [bool; 2]) -> Result<Vec<Station>> {
    let a = if low { r.clone() } else { Q::zero() };
    let b = if high { len - r } else { len.clone() };
    if a >= b {
        return Err("overlapping contact stations");
    }
    let mut list = vec![Station {
        start: a.clone(),
        width: &b - &a,
        side: None,
        boundary: [(!low).then_some(0), (!high).then_some(1)],
    }];
    if low {
        list.push(Station {
            start: a,
            width: -r,
            side: Some(0),
            boundary: [None, Some(0)],
        });
    }
    if high {
        list.push(Station {
            start: b,
            width: r.clone(),
            side: Some(1),
            boundary: [None, Some(1)],
        });
    }
    Ok(list)
}

struct Block {
    base: Point3,
    dirs: [Point3; 3],
    c: Cell,
    cuts: [Vec<Station>; 3],
}

impl Block {
    fn new(
        s: &Stock,
        c: Cell,
        p: &Closure,
        r: &Q,
        b: &crate::bracket::BezierBlock<Q>,
    ) -> Result<Self> {
        let base = s.view.points[c[0]].clone();
        let delta = [1, 2, 4].map(|i| difference(&s.view.points[c[i]], &base));
        let dirs = [
            support::unit(delta[0].clone())?,
            support::unit(delta[1].clone())?,
            support::unit(delta[2].clone())?,
        ];
        if dot(&dirs[0], &cross(&dirs[1], &dirs[2])) != Q::one() {
            return Err("stations require orthogonal directions");
        }
        let lengths = [0, 1, 2].map(|i| dot(&dirs[i], &delta[i]));
        // Check the entire homogeneous hull of every side. Coincident
        // samples or just eight matching corners are insufficient.
        let shape = b.degrees.map(|d| d + 1);
        for at in spline_tensor::coordinates(shape) {
            let h = &b.controls[spline_tensor::index(shape, at)];
            let x = difference(&support::xyz(h), &base);
            for k in 0..3 {
                if at[k] == 0 && !dot(&x, &dirs[k]).is_zero()
                    || at[k] == b.degrees[k] && dot(&x, &dirs[k]) != lengths[k]
                {
                    return Err("nonplanar station boundary");
                }
            }
        }
        let cuts = |k: usize| {
            let e = [c[0], c[1 << k]];
            stations(
                &lengths[k],
                r,
                [p.marked.contains(&e), p.marked.contains(&[e[1], e[0]])],
            )
        };
        Ok(Self {
            base,
            dirs,
            c,
            cuts: [cuts(0)?, cuts(1)?, cuts(2)?],
        })
    }
}

struct Frame {
    origin: Point3,
    vector: [Point3; 3],
    at: [[Option<usize>; 2]; 3],
    sides: [Face; 6],
    corner: usize,
    rails: Vec<Rail>,
}

impl Frame {
    fn new(b: &Block, s: &Stock, sites: [&Station; 3], p: &Closure) -> Result<Self> {
        let mut origin = b.base.clone();
        let vector = from_fn(|j| {
            origin = add(&origin, &mul(&b.dirs[j], &sites[j].start));
            mul(&b.dirs[j], &sites[j].width)
        });
        let sides = cycles(&b.c).map(key);
        let v = (0..3)
            .map(|k| sites[k].side.unwrap_or_default() << k)
            .sum::<usize>();
        let mut rails = vec![];
        for axis in 0..3 {
            let mut axes = super::super::native::tangents(axis);
            if axes.iter().any(|&a| sites[a].side.is_none()) {
                continue;
            }
            let edge = key([b.c[v], b.c[v ^ (1 << axis)]]);
            let Some(&first) = p.first.get(&edge) else {
                continue;
            };
            let index = |a: usize| 2 * a + sites[a].side.unwrap();
            if sides[index(axes[0])] != first {
                axes.swap(0, 1);
            }
            if sides[index(axes[0])] != first {
                return Err("lost contact orientation");
            }
            rails.push(Rail {
                axes,
                edge,
                region: s.view.regions[&first],
            });
        }
        Ok(Self {
            origin,
            vector,
            at: sites.map(|c| c.boundary),
            sides,
            corner: b.c[v],
            rails,
        })
    }

    fn on(&self, q: &Point3, k: usize) -> Option<usize> {
        if q[k].is_zero() {
            self.at[k][0]
        } else if q[k].is_one() {
            self.at[k][1]
        } else {
            None
        }
    }

    fn world(&self, q: &Point3) -> Point3 {
        let mut x = self.origin.clone();
        for (u, d) in q.iter().zip(&self.vector) {
            x = add(&x, &mul(d, u));
        }
        x
    }

    fn vertex(&self, q: &Point3, c: Cell) -> (Vec<usize>, Point3) {
        let x = self.world(q);
        let mut link = vec![];
        for (i, v) in c.into_iter().enumerate() {
            if (0..3).all(|k| self.on(q, k).is_none_or(|s| s == ((i >> k) & 1))) {
                link.push(v);
            }
        }
        link.sort_unstable();
        (link, x)
    }

    fn identify(&self, q: [&Point3; 4], s: &Stock, kind: Finish) -> Option<Tag> {
        for k in 0..3 {
            if let Some(side) = self.on(q[0], k) {
                if q.iter().all(|x| self.on(x, k) == Some(side)) {
                    return s
                        .view
                        .regions
                        .get(&self.sides[2 * k + side])
                        .map(|&i| (i, None, None));
                }
            }
        }
        self.treatment(q, kind)
    }

    fn treatment(&self, q: [&Point3; 4], kind: Finish) -> Option<Tag> {
        if self.rails.len() == 3
            && kind == Finish::Round
            && q.iter().all(|x| x.iter().sum::<Q>() == Q::one())
        {
            return Some((self.rails[0].region, None, Some(self.corner)));
        }
        for r in &self.rails {
            let [a, b] = r.axes;
            if q.iter().all(|x| &x[a] + &x[b] == Q::one()) {
                return Some((r.region, Some(r.edge), None));
            }
        }
        None
    }
}

type Tag = (usize, Option<Edge>, Option<usize>);

#[derive(Default)]
struct Mesh {
    nets: lift::Charts,
    parents: Vec<WideNurbsVolume>,
    cells: Vec<Cell>,
    tags: Map<Face, Tag>,
    ids: Map<(Vec<usize>, Point3), usize>,
}

impl Mesh {
    fn insert(
        &mut self,
        f: &Frame,
        original: Option<(&Stock, Cell)>,
        shell: bool,
        mut piece: Piece,
        kind: Finish,
    ) -> Result<()> {
        let q = piece.q.each_ref().map(|u| match original {
            Some((_, c)) => f.vertex(u, c),
            None => (vec![], f.world(u)),
        });
        let [a, b, d] = [1, 2, 4].map(|i| difference(&q[i].1, &q[0].1));
        let sign = dot(&a, &cross(&b, &d));
        if sign.is_zero() {
            return Err("flat incidence flag");
        }
        let mut cell = q.map(|key| {
            let n = self.ids.len();
            *self.ids.entry(key).or_insert(n)
        });
        if sign.is_negative() {
            for i in (0..8).step_by(2) {
                cell.swap(i, i + 1);
                piece.q.swap(i, i + 1);
            }
        }
        let parent = piece.parent(f, self.cells.len(), shell, &mut self.nets)?;
        for corners in cycles(&[0, 1, 2, 3, 4, 5, 6, 7]) {
            let points = corners.map(|i| &piece.q[i]);
            let tag = match original {
                Some((s, _)) => f.identify(points, s, kind),
                None => f.treatment(points, kind),
            };
            if let Some(tag) = tag {
                let face = key(corners.map(|i| cell[i]));
                if self.tags.insert(face, tag).is_some() && original.is_some() {
                    return Err("duplicated exterior sector");
                }
            }
        }
        self.parents.push(parent);
        self.cells.push(cell);
        Ok(())
    }
}

pub(super) fn place(
    s: &Stock,
    source: &WideNurbsBody,
    specs: &Map<Edge, (Q, Finish)>,
    r: &Q,
    budget: usize,
) -> std::result::Result<FittedView, String> {
    if specs.keys().all(|e| s.view.turns[e] == Turn::Convex) {
        match direct(s, source, specs, r, budget) {
            Ok(m) => return Ok(m),
            Err(a) => {
                return signed::place(s, source, specs, r, budget).map_err(|b| format!("{a}, {b}"))
            }
        }
    }
    signed::place(s, source, specs, r, budget)
}

fn direct(
    s: &Stock,
    source: &WideNurbsBody,
    specs: &Map<Edge, (Q, Finish)>,
    r: &Q,
    budget: usize,
) -> std::result::Result<FittedView, String> {
    let kind = specs.values().next().ok_or("no stations")?.1;
    let closure = Closure::new(s, specs, budget)?;
    let mut mesh = Mesh::default();
    let spans = crate::nurbs_body::layer_cells(source, budget)?;
    for (&cell, span) in s.view.cells.iter().zip(spans) {
        let b = Block::new(s, cell, &closure, r, &span.block)?;
        for at in spline_tensor::coordinates(b.cuts.each_ref().map(Vec::len)) {
            let sites = from_fn(|k| &b.cuts[k][at[k]]);
            let frame = Frame::new(&b, s, sites, &closure)?;
            let active = (0..3)
                .filter(|&j| sites[j].side.is_some())
                .collect::<Vec<_>>();
            let pieces = split::split(&active, &frame.rails, closure.diagonal, kind)?;
            if mesh.cells.len() + pieces.len() > budget {
                return Err("station cell budget exceeded".into());
            }
            for piece in pieces {
                mesh.insert(&frame, Some((s, cell)), false, piece, kind)?;
            }
        }
    }
    finish_mesh(mesh, source, specs)
}
fn finish_mesh(
    mesh: Mesh,
    source: &WideNurbsBody,
    specs: &Map<Edge, (Q, Finish)>,
) -> std::result::Result<FittedView, String> {
    let topology = Complex::build(&mesh.cells)?;
    let surface: Set<_> = topology
        .owners
        .iter()
        .filter(|(_, r)| r.len() == 1)
        .map(|(&f, _)| f)
        .collect();
    if surface != mesh.tags.keys().copied().collect()
        || specs.keys().copied().collect::<Set<_>>()
            != mesh.tags.values().filter_map(|t| t.1).collect()
    {
        return Err("unmatched contact station or lost rail".into());
    }
    let view = assemble::collect(&mesh.cells, source, mesh.parents, 1, |q, region| {
        Ok(mesh
            .tags
            .get(&key(q))
            .map(|&(i, e, v)| (i, vec![(region, e, v)])))
    })?;
    runout::check(Set::new(), &view)?;
    Ok(view)
}
