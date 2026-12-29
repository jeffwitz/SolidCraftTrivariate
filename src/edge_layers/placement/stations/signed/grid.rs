//! A signed cell of the orthogonal arrangement. Its boundary comes
//! solely from the exact outward normals and real turns of the operand.
//! Internal cuts of the original analysis partition are immaterial.
use super::*;

struct Plane {
    sign: bool,
    owner: usize,
    rim: Set<Edge>,
}

pub(super) struct Grid {
    pub axes: [Point3; 3],
    pub levels: [Vec<Q>; 3],
    points: Vec<Point3>,
    planes: Map<(usize, Q), Plane>,
    pub shadow: [usize; 3],
    pub inside: bool,
}

fn alignment(axes: &[Point3; 3], n: &Point3) -> Result<(usize, bool)> {
    axes.iter()
        .enumerate()
        .find_map(|(j, d)| {
            let a = dot(d, n);
            a.abs().is_one().then_some((j, a.is_positive()))
        })
        .ok_or("nonorthogonal wall")
}

impl Grid {
    pub fn from(s: &Stock, selected: &Map<Edge, (Q, Finish)>, budget: usize) -> Result<Self> {
        let edge = selected.keys().next().ok_or("empty signed station")?;
        let inside = s.view.turns[edge] == Turn::Convex;
        let faces = &s.topology.boundary[edge];
        let (a, b) = (s.normals[&faces[0]].clone(), s.normals[&faces[1]].clone());
        if !dot(&a, &b).is_zero() || !s.tubes.is_empty() {
            return Err("nonorthogonal support field");
        }
        let axes = [a.clone(), b.clone(), cross(&a, &b)];
        let points: Vec<Point3> = s
            .view
            .points
            .iter()
            .map(|p| from_fn(|j| dot(&axes[j], p)))
            .collect();
        let mut planes: Map<_, Plane> = Map::new();
        let mut levels: [Set<Q>; 3] = from_fn(|_| Set::new());
        for (&f, n) in &s.normals {
            let (j, sign) = alignment(&axes, n)?;
            let z = points[f[0]][j].clone();
            levels[j].insert(z.clone());
            let owner = s.view.regions[&f];
            let entry = planes.entry((j, z)).or_insert_with(|| Plane {
                sign,
                owner,
                rim: Set::new(),
            });
            if entry.sign != sign {
                return Err("opposing plane sectors");
            }
            for e in rim(s.topology.cycle[&f]) {
                if s.view.turns[&e] != Turn::Smooth {
                    entry.rim.insert(e);
                }
            }
        }
        let levels = levels.map(|v| v.into_iter().collect::<Vec<_>>());
        let count = levels
            .iter()
            .try_fold(1usize, |x, v| x.checked_mul(v.len().checked_sub(1)?));
        if count.is_none_or(|n| n == 0 || n > budget) {
            return Err("orthogonal arrangement budget");
        }
        let mut g = Self {
            planes,
            levels,
            points,
            axes,
            inside,
            shadow: [0; 3],
        };
        let [l, h] = edge.map(|i| &g.points[i][2]);
        let mid = (l + h) * fraction(1, 2);
        let i = g.levels[2].partition_point(|x| x < &mid);
        if i == 0 || i == g.levels[2].len() {
            return Err("missing axial interval");
        }
        g.shadow[2] = i - 1;
        for a in 0..2 {
            let index = g.levels[a]
                .binary_search(&g.points[edge[0]][a])
                .map_err(|_| "missing support level")?;
            g.shadow[a] = index
                .checked_sub(inside as usize)
                .ok_or("no inward layer")?;
            if g.shadow[a] + 1 >= g.levels[a].len() {
                return Err("no outward layer");
            }
        }
        if g.solid(g.shadow) != inside {
            return Err("wrong chamber occupancy");
        }
        Ok(g)
    }

    pub fn verify(&self, s: &Stock, body: &WideNurbsBody) -> Result<()> {
        for (&f, n) in &s.normals {
            let (k, _) = alignment(&self.axes, n)?;
            let o = self.planes[&(k, self.points[f[0]][k].clone())].owner;
            let a = &body.boundary_regions[o];
            let b = &body.boundary_regions[s.view.regions[&f]];
            if a.lineage != b.lineage {
                return Err("ambiguous planar ownership");
            }
        }
        for (&e, &turn) in &s.view.turns {
            if turn == Turn::Smooth {
                continue;
            }
            if (0..3)
                .filter(|&j| self.points[e[0]][j] != self.points[e[1]][j])
                .count()
                != 1
            {
                return Err("unresolved sharp rail");
            }
        }
        Ok(())
    }

    // Cast through open arrangement chambers. Only real turn lines
    // enter the winding parity. Smooth seams cancel by exact incidence.
    pub fn solid(&self, i: [usize; 3]) -> bool {
        let mid: Point3 =
            from_fn(|k| (&self.levels[k][i[k]] + &self.levels[k][i[k] + 1]) * fraction(1, 2));
        let mut solid = false;
        for ((j, x), p) in &self.planes {
            if *j != 0 || x <= &mid[0] {
                continue;
            }
            for &e in &p.rim {
                let [a, b] = e.map(|v| &self.points[v]);
                if (a[2] > mid[2]) != (b[2] > mid[2]) && a[1] > mid[1] {
                    solid = !solid;
                }
            }
        }
        solid
    }

    pub fn side(&self, e: Edge, n: &Point3) -> Result<usize> {
        let (j, plus) = alignment(&self.axes, n)?;
        let side = usize::from(plus == self.inside);
        let level = &self.levels[j][self.shadow[j] + side];
        if e.iter().any(|&v| &self.points[v][j] != level) {
            return Err("rails span multiple contact chambers");
        }
        Ok(2 * j + side)
    }

    pub fn check_rail(&self, e: Edge, k: usize) -> Result<()> {
        let [a, b] = key(e.map(|v| self.points[v][k].clone()));
        let i = self.shadow[k];
        if a != self.levels[k][i] || b != self.levels[k][i + 1] {
            return Err("partial chamber rail");
        }
        Ok(())
    }

    pub fn region(&self, q: [&Point3; 4]) -> Result<usize> {
        for j in 0..3 {
            let z = dot(&self.axes[j], q[0]);
            if q.iter().all(|p| dot(&self.axes[j], p) == z) {
                let a = difference(q[1], q[0]);
                let b = difference(q[3], q[0]);
                let sign = dot(&cross(&a, &b), &self.axes[j]);
                if let Some(p) = self.planes.get(&(j, z)) {
                    if !sign.is_zero() && sign.is_positive() == p.sign {
                        return Ok(p.owner);
                    }
                }
            }
        }
        Err("unmatched oriented exterior sector")
    }
}
