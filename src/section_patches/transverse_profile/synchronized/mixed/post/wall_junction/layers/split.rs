use super::*;
use crate::exact::{bezier, spline::SplineError, spline_tensor::map_axis};
use sheets::Request;

pub(super) struct Partition {
    pub mesh: Mesh,
    pub children: Vec<Child>,
    pub boundary: BTreeMap<Side, usize>,
    pub orders: Vec<usize>,
    pub parents: Vec<Option<usize>>,
}

type Grid = [Vec<Q>; 3];
type Slot = [usize; 3];
fn grids(n: usize, sheets: &[Sheet]) -> Vec<Grid> {
    let mut result = vec![std::array::from_fn(|_| vec![Q::zero(), Q::one()]); n];
    for s in sheets {
        for &i in &s.parents {
            result[i][s.axis].splice(1..1, s.cuts.iter().cloned());
        }
    }
    result
}

fn restricted(points: &[H], bounds: &Bounds) -> Result<Vec<H>> {
    let mut p = points.to_vec();
    for (a, [lo, hi]) in bounds.iter().enumerate() {
        if !lo.is_zero() || !hi.is_one() {
            p = map_axis([4; 3], &p, a, |line| {
                bezier::restrict(line, lo, hi).map_err(|_| SplineError::OutsideDomain)
            })
            .map_err(|_| "rail_restriction")?
            .1;
        }
    }
    Ok(p)
}

impl Partition {
    fn add(
        &mut self,
        source: &Mesh,
        i: usize,
        bounds: Bounds,
        requests: &[Request],
    ) -> Result<usize> {
        let mut e = source.elements[i].clone();
        let start = e.first;
        e.first = self.mesh.points.len();
        e.window = [bounds[1].clone(), bounds[2].clone()];
        self.mesh
            .points
            .extend(restricted(&source.points[start..start + 64], &bounds)?);
        self.mesh.elements.push(e);
        let ribbons = requests
            .iter()
            .filter(|r| {
                r.ends.iter().all(|&(axis, upper)| {
                    if upper {
                        bounds[axis][1].is_one()
                    } else {
                        bounds[axis][0].is_zero()
                    }
                })
            })
            .map(|r| r.span)
            .collect();
        self.children.push(Child {
            source: i,
            bounds,
            ribbons,
        });
        Ok(self.children.len() - 1)
    }

    fn join(
        &mut self,
        left: usize,
        right: usize,
        axis: usize,
        order: usize,
        source: Option<usize>,
    ) {
        self.mesh.faces.push(Face::new(left, right, axis));
        self.orders.push(order);
        self.parents.push(source);
    }
}

pub(super) fn partition(
    source: &Mesh,
    labels: &Labels,
    spline: &Spline,
    sheets: &[Sheet],
    requests: &[Vec<Request>],
) -> Result<Partition> {
    let grids = grids(source.elements.len(), sheets);
    let mut out = Partition {
        mesh: Mesh {
            elements: vec![],
            points: vec![],
            faces: vec![],
        },
        children: vec![],
        boundary: BTreeMap::new(),
        orders: vec![],
        parents: vec![],
    };
    let mut slots = vec![];
    for (i, g) in grids.iter().enumerate() {
        let mut local = BTreeMap::<Slot, usize>::new();
        for at in crate::exact::spline_tensor::coordinates(g.each_ref().map(|v| v.len() - 1)) {
            let bounds = std::array::from_fn(|a| [g[a][at[a]].clone(), g[a][at[a] + 1].clone()]);
            let j = out.add(source, i, bounds, &requests[i])?;
            for axis in 0..3 {
                if at[axis] > 0 {
                    let mut prev = at;
                    prev[axis] -= 1;
                    out.join(local[&prev], j, axis, 2, None);
                }
                for (high, outer) in [
                    (false, at[axis] == 0),
                    (true, at[axis] + 2 == g[axis].len()),
                ] {
                    if outer {
                        if let Some(&Some(label)) = labels.get(&(i, axis, high)) {
                            out.boundary.insert((j, axis, high), label);
                        }
                    }
                }
            }
            local.insert(at, j);
        }
        slots.push(local);
    }
    for (k, f) in spline.faces.iter().enumerate() {
        let [i, j] = f.pair;
        let axis = f.axis;
        for (&at, &left) in &slots[i] {
            if at[axis] + 2 != grids[i][axis].len() {
                continue;
            }
            let mut next = at;
            next[axis] = 0;
            let right = *slots[j].get(&next).ok_or("rail_open_sheet")?;
            out.join(left, right, axis, f.order, Some(k));
        }
    }
    if !out.mesh.exterior_sides()?.keys().eq(out.boundary.keys()) {
        return Err("rail_boundary");
    }
    Ok(out)
}
