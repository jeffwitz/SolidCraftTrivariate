//! Core-only substitution. The retained collar supplies the entire outside
//! trace of the new annulus, including the angular gauge and axial clock.
use super::*;
use crate::{
    analysis_annulus::{self as ring, q, xy},
    analysis_pocket, analysis_recipe,
    exact::{
        bezier,
        planar::{self, Point},
        regular,
        speed::Net,
        sweep,
        vector::encode_homogeneous_q,
    },
};
use num_traits::Zero;

// A straight side of the U1 fill polygon may be split into several
// collinear segments. Prove convexity without rejecting those segments.
fn perimeter(columns: &[Column]) -> Result<(Vec<Net>, Vec<Point>)> {
    let mut rails = Vec::new();
    for c in columns {
        let e = &c.elements[0];
        let a: Net = (0..=e.degree[1])
            .map(|j| {
                let [x, y, _, w] = &e.net[3 * j];
                [x.clone(), y.clone(), w.clone()]
            })
            .collect();
        let (p, r) = (xy(&a[0]), xy(a.last().unwrap()));
        if p == r || sweep::aligned_line(&a, &p, &r)? != a {
            return Err("nonlinear protected side");
        }
        rails.push(a);
    }
    let p: Vec<_> = rails.iter().map(|a| xy(&a[0])).collect();
    for (i, a) in rails.iter().enumerate() {
        let b = &p[(i + 1) % p.len()];
        if xy(a.last().unwrap()) != *b || p.iter().any(|c| planar::orient(&p[i], b, c) < Q::zero())
        {
            return Err("nonconvex protected core");
        }
    }
    Ok((rails, p))
}

// Subdivide only the proof: exact rational convex hulls on smaller
// parameter intervals can establish strict separation when a *control*
// touches a protected side but the actual curve stays clear of it.
fn strictly_inside(net: &Net, polygon: &[Point], depth: usize) -> bool {
    let inside = |h: &[Q; 3]| {
        let x = xy(h);
        polygon
            .iter()
            .enumerate()
            .all(|(i, a)| planar::orient(a, &polygon[(i + 1) % polygon.len()], &x) > Q::zero())
    };
    if net.iter().all(inside) {
        return true;
    }
    if depth == 0 || !inside(&net[0]) || !inside(net.last().unwrap()) {
        return false;
    }
    let (a, b) = bezier::split(net, &(q(1) / q(2)));
    strictly_inside(&a, polygon, depth - 1) && strictly_inside(&b, polygon, depth - 1)
}

// The uniform outer stations stay where they were. The inner stations
// meet the exact floor and move affinely on either side of it. We blend
// in homogeneous coordinates: weights are independent of height and the
// physical height remains strictly increasing on every vertical fibre.
struct Stations {
    height: Q,
    layers: usize,
    floor: Q,
    index: usize,
}
impl Stations {
    fn levels(&self, k: usize) -> [Q; 2] {
        let outer = &self.height * q(k) / q(self.layers);
        let inner = if self.index == 0 {
            outer.clone()
        } else if k <= self.index {
            &self.floor * q(k) / q(self.index)
        } else {
            &self.floor
                + (&self.height - &self.floor) * q(k - self.index) / q(self.layers - self.index)
        };
        [inner, outer]
    }
    fn bridge(&self, a: &Net, b: &Net) -> Result<Vec<Element>> {
        let d = a.len().max(b.len()) - 1;
        let [a, b] = [bezier::elevate(a, d)?, bezier::elevate(b, d)?];
        let degree = [2, d, 2];
        let mut spans = vec![];
        for k in 0..self.layers {
            let lo = self.levels(k);
            let hi = self.levels(k + 1);
            let mut rows = Vec::new();
            for j in 0..=d {
                for t in 0..=2 {
                    let ends = std::array::from_fn::<_, 2, _>(|i| {
                        let [x, y, w] = &[&a, &b][i][j];
                        let z = (&lo[i] * q(2 - t) + &hi[i] * q(t)) / q(2);
                        [x.clone(), y.clone(), w * z, w.clone()]
                    });
                    rows.push(bezier::elevate(&ends, 2)?);
                }
            }
            let net: Vec<_> = (0..=2)
                .flat_map(|i| rows.iter().map(move |r| r[i].clone()))
                .collect();
            let proof = regular::certify(
                degree,
                &encode_homogeneous_q(&net)?,
                &q(crate::tolerance::SHARED_MAX_KAPPA),
            )
            .map_err(|_| "cavity bridge not certified")?;
            spans.push(Element { degree, net, proof });
        }
        Ok(spans)
    }
}

// Cyclic correspondence only. The outer polygon is simple and the inner
// boundary has one turn strictly inside it. Positive oriented planar charts
// with matching sides cover that annulus once by boundary winding. The
// 3-D certificate implies planar positivity since dz/dw > 0 and xy is
// independent of the axial parameter. No projection onto a neighbouring face.
fn pair(outer: &[Net], inner: &[Net], stations: &Stations) -> Result<(usize, Vec<Vec<Element>>)> {
    let n = outer.len();
    let mut shifts: Vec<_> = (0..n).collect();
    shifts.sort_by_cached_key(|&s| {
        (0..n)
            .map(|i| {
                let [x, y] = planar::sub(&xy(&outer[i][0]), &xy(&inner[(i + s) % n][0]));
                x.pow(2) + y.pow(2)
            })
            .sum::<Q>()
    });
    for s in shifts {
        let mut spans = vec![];
        for (i, b) in outer.iter().enumerate() {
            let Ok(column) = stations.bridge(&inner[(i + s) % n], b) else {
                break;
            };
            if pack(String::from("candidate"), &column, true).is_err() {
                break;
            }
            spans.push(column);
        }
        if spans.len() == n {
            return Ok((s, spans));
        }
    }
    Err("no certified cavity correspondence")
}

impl Compiled {
    pub(in crate::section_patches) fn cavity(&self, recipe: &Json) -> Result<Self> {
        if self.opening.is_some() || self.cap.is_some() || self.local {
            return Err("need an untreated compiled solid");
        }
        let (hole, floor, height) = analysis_recipe::cavity_input(recipe)?;
        let layers = self.layers;
        let index = if floor.is_zero() {
            0
        } else {
            (1..layers)
                .min_by_key(|i| (q(*i) * &height - q(layers) * &floor).pow(2))
                .ok_or("no floor station")?
        };
        let mut v = self.view(usize::MAX)?;
        let n = v
            .columns
            .iter()
            .take_while(|c| matches!(c.wall, Some((1, 0, _))))
            .count();
        if n < 6 || n % 2 != 0 || v.columns[n..].iter().any(|c| c.wall.is_some()) {
            return Err("not a single protected core");
        }
        v.columns.truncate(n);
        let (outer, p) = perimeter(&v.columns)?;
        let count: usize = hole.rails.iter().map(|r| r.charts.len()).sum();
        if count == 0 || n % count != 0 {
            return Err("incompatible protected cycle count");
        }
        let arcs = ring::arcs(&hole, n / count)?;
        ring::fan(&arcs, &[])?;
        if !arcs.iter().all(|a| strictly_inside(&a.net, &p, 6)) {
            return Err("cavity not inside stock core or separation unproved");
        }
        let inner: Vec<Net> = arcs
            .iter()
            .map(|a| {
                let [w, _] = sweep::common(&a.net, &xy(&a.net[0]), &xy(a.net.last().unwrap()))?;
                Ok(w)
            })
            .collect::<Result<_>>()?;
        let stations = Stations {
            height,
            layers,
            floor,
            index,
        };
        let (s, spans) = pair(&outer, &inner, &stations)?;
        for (i, elements) in spans.into_iter().enumerate() {
            let arc = &arcs[(i + s) % n];
            let source = analysis_recipe::trace(&hole, arc.rail, arc.chart, arc.interval.clone());
            v.columns.push(Column {
                elements,
                wall: Some((0, index, source)),
            });
        }
        v.opening = Some(hole.operation);
        if index > 0 {
            v.floor_layer = Some(index);
            let disk = analysis_pocket::fill(
                inner,
                &(&stations.floor / q(index)),
                index,
                &q(crate::tolerance::SHARED_MAX_KAPPA),
                None,
            )?;
            analysis_recipe::append_disk(&mut v, disk, vec![]);
        }
        Self::assemble(recipe, v, &self.body.parents[..n])
    }
}
