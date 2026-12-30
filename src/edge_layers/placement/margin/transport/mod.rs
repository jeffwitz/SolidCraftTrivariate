//! Free margins on independent surface charts. A block can have any
//! tensor ordering. Its far face can vary in depth, provided projection
//! along the entry normal and the rational weights are unchanged.
use super::*;
use crate::nurbs_interface::tangent_axes as tangents;
use spline_tensor::{coordinates, index};
mod attach;
mod coverage;
mod hinge;
mod shape;

type Index = [usize; 3];

struct Patch<'a> {
    parent: &'a Parent,
    xyz: Vec<Point3>,
    // Keyed by local parameter and side. Slots refer to the common
    // support frame and are independent of tensor orientation.
    entries: Map<(usize, bool), Slot>,
}
#[derive(Clone, Copy)]
struct Landing {
    id: usize,
    side: usize,
    axis: usize,
    front: bool,
    wall: usize,
    upper: bool,
    slot: Slot,
}
impl Landing {
    fn along(self) -> usize {
        3 - self.axis - self.wall
    }
    fn station(self, index: usize, p: &Parent) -> Index {
        let mut at = [0; 3];
        at[self.along()] = index;
        at[self.axis] = self.front as usize;
        at[self.wall] = end(p.shape, self.wall, self.upper);
        at
    }
}
fn end(shape: Index, k: usize, top: bool) -> usize {
    usize::from(top) * (shape[k] - 1)
}
fn at(mut idx: Index, k: usize, x: usize) -> Index {
    idx[k] = x;
    idx
}
fn surface(shape: Index, k: usize, top: bool) -> impl Iterator<Item = Index> {
    let pos = end(shape, k, top);
    coordinates(at(shape, k, 1)).map(move |v| at(v, k, pos))
}
impl Patch<'_> {
    fn get(&self, idx: Index) -> &Point3 {
        &self.xyz[index(self.parent.shape, idx)]
    }
    fn weight(&self, idx: Index) -> Q {
        Q::from_integer(self.parent.controls[index(self.parent.shape, idx)][3].into())
    }
    fn on(&self, axis: usize, top: bool, k: usize, v: &Q) -> bool {
        surface(self.parent.shape, axis, top).all(|a| &self.get(a)[k] == v)
    }
}

/// Routing hint only. The actual support, clearance, weights and
/// orientation are checked independently on every chart.
pub(super) fn varying_depth(p: &Parent) -> bool {
    if p.validate().is_err() {
        return false;
    }
    (0..3).filter(|&k| p.shape[k] == 2).any(|k| {
        let mut original: Option<Point3> = None;
        let mut different = false;
        for i in surface(p.shape, k, false) {
            let h = p.controls[index(p.shape, i)];
            let f = p.controls[index(p.shape, at(i, k, 1))];
            if h[3] != f[3] {
                return false;
            }
            let delta: Point3 =
                from_fn(|j| Q::new(num_bigint::BigInt::from(f[j]) - h[j], h[3].into()));
            if let Some(axis) = &original {
                if delta != *axis {
                    if cross(axis, &delta).iter().any(|q| !q.is_zero()) {
                        return false;
                    }
                    different = true;
                }
            } else {
                original = Some(delta);
            }
        }
        different
    })
}

/// Support normals identify the transverse planes. The third direction
/// only fixes a basis on their intersection, never a tolerance for fit.
fn frame(picks: &[Selection<'_>]) -> Result<[Point3; 3]> {
    let mut support = Map::new();
    for pick in picks {
        for (_, face) in &pick.seed.faces {
            if let NamedSupport::Plane(n) = face {
                if dot(n, n) != Q::one() {
                    return Err("non-unit stock support");
                }
                let axis = n
                    .iter()
                    .position(|a| !a.is_zero())
                    .ok_or("zero stock support")?;
                let e = mul(n, &n[axis].signum());
                if support.insert(axis, e.clone()).is_some_and(|v| e != v) {
                    return Err("unrelated margin frames");
                }
            }
        }
    }
    let mut planes = support.into_values();
    let y = planes.next().ok_or("no planar entry")?;
    let z = if let Some(z) = planes.next() {
        z
    } else {
        let free = y.iter().position(Q::is_zero).ok_or("no common axis")?;
        from_fn(|j| if j == free { Q::one() } else { Q::zero() })
    };
    if planes.next().is_some() || !dot(&y, &z).is_zero() {
        return Err("incompatible projected margins");
    }
    Ok([cross(&y, &z), y, z])
}

fn read<'a>(
    src: &'a WideNurbsBody,
    picks: &[Selection<'_>],
    d: Q,
) -> Result<(Grid, Vec<Patch<'a>>)> {
    let frame = frame(picks)?;
    let charts = src
        .parents
        .iter()
        .map(|p| {
            if p.domain().map_err(|_| "invalid margin domain")? != [unit(); 3] {
                return Err("non-unit margin domain");
            }
            let xyz = p
                .controls
                .iter()
                .map(|h| {
                    let pt = from_fn(|j| Q::new(h[j].into(), h[3].into()));
                    frame.each_ref().map(|e| dot(&pt, e))
                })
                .collect();
            Ok(Patch {
                parent: p,
                xyz,
                entries: Map::new(),
            })
        })
        .collect::<Result<Vec<_>>>()?;
    let limits = from_fn(|k| {
        let pts = charts.iter().flat_map(|p| p.xyz.iter().map(|v| &v[k]));
        [
            pts.clone().min().unwrap().clone(),
            pts.max().unwrap().clone(),
        ]
    });
    let mut grid = Grid {
        frame,
        limits,
        jobs: Map::new(),
        guards: Map::new(),
        reach: &d * fraction(3, 1),
        widest: d,
    };
    for pick in picks {
        grid.resolve(pick.seed, &pick.treatment)?;
    }
    Ok((grid, charts))
}

pub(super) fn project(
    src: &WideNurbsBody,
    seeds: &[Selection<'_>],
    d: Q,
    budget: usize,
) -> Result<Placement> {
    let (grid, mut charts) = read(src, seeds, d)?;
    let strips = coverage::find(src, &grid, &mut charts)?;
    if src.parents.len() + strips.len() > budget {
        return Err("margin budget");
    }
    let mut parents = charts
        .iter()
        .map(|c| shape::core(c, &grid))
        .collect::<Result<Vec<_>>>()?;
    let mut links = src.interfaces.clone();
    hinge::adjust(&charts, &grid, &mut parents, &mut links)?;
    attach::complete(src, &charts, &grid, &strips, parents, links)
}
