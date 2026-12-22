//! One through opening in convex stock. Certified sketch-frame construction.
pub use crate::exact::sweep::Proof;
use crate::{
    analysis_rails::{self as rails, Cycle, Entity},
    exact::{
        bezier::{self, Q},
        planar::{self, cross2, dot, sub, Point},
        speed::Net,
        sweep::{self, Result},
    },
};
use num_traits::{One, Zero};

pub struct Request<'a> {
    pub stock: &'a str,
    pub removal: &'a str,
    pub outer: &'a [Entity<'a>],
    pub inner: &'a [Entity<'a>],
    pub height: Q,
    pub layers: usize,
    pub radial_break: Q,
    pub max_elements: usize,
    pub max_kappa: Q,
    pub speed_ratio: Q,
    pub chart_budget: usize,
}

/// Controls ordered (radial, around, axial), axial index fastest.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Element {
    pub degree: [usize; 3],
    pub net: Vec<[Q; 4]>,
    pub proof: Proof,
}

#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Sector {
    pub rail: usize,
    pub chart: usize,
    /// Oriented interval in the chart's local clock, not the sketch knots.
    pub interval: [Q; 2],
    pub outer_rail: usize,
    pub outer_interval: [Q; 2],
    /// Indexed by radial layer, then axial layer.
    pub elements: [Vec<Element>; 2],
}

#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Mesh {
    pub stock: Cycle,
    pub hole: Cycle,
    /// Cyclic order; angular high of i is angular low of (i+1) mod n.
    pub sectors: Vec<Sector>,
}

pub(crate) fn q(n: usize) -> Q {
    Q::from_integer(n.into())
}
pub(crate) fn xy(h: &[Q; 3]) -> Point {
    [&h[0] / &h[2], &h[1] / &h[2]]
}
fn stock_polygon(stock: &Cycle) -> Result<Vec<Point>> {
    let mut p = Vec::new();
    for rail in &stock.rails {
        let [c] = rail.charts.as_slice() else {
            return Err("unsupported stock event");
        };
        if c.controls.len() != 2 || c.controls[0][2] != c.controls[1][2] {
            return Err("stock requires affine edges");
        }
        p.push(xy(&c.controls[0]));
    }
    if p.len() < 3 {
        return Err("short stock polygon");
    }
    for i in 0..p.len() {
        let j = (i + 1) % p.len();
        if (0..p.len())
            .any(|k| k != i && k != j && planar::orient(&p[i], &p[j], &p[k]) <= Q::zero())
        {
            return Err("stock not strictly convex and counterclockwise");
        }
    }
    Ok(p)
}

#[derive(Clone)]
pub(crate) struct Arc {
    pub(crate) rail: usize,
    pub(crate) chart: usize,
    pub(crate) interval: [Q; 2],
    pub(crate) net: Net,
}

pub(crate) fn arcs(hole: &Cycle, count: usize) -> Result<Vec<Arc>> {
    let mut arcs = Vec::new();
    for (rail, r) in hole.rails.iter().enumerate() {
        for (chart, c) in r.charts.iter().enumerate() {
            for i in 0..count {
                let [a, b] = [q(i) / q(count), q(i + 1) / q(count)];
                arcs.push(Arc {
                    rail,
                    chart,
                    net: bezier::restrict(&c.controls, &a, &b)?,
                    interval: [a, b],
                });
            }
        }
    }
    let vertices: Vec<_> = arcs.iter().map(|a| xy(&a.net[0])).collect();
    if planar::signed_area(&vertices) < Q::zero() {
        arcs.reverse();
        for a in &mut arcs {
            a.net.reverse();
            a.interval.reverse();
        }
    }
    Ok(arcs)
}

/// Each positive rational arc stays in its own open angular wedge. Strict
/// polar ordering of every pair of controls implies strictly increasing
/// angle (pair terms i<j in X × X' have factor j-i). One upward crossing
/// of the positive horizontal ray excludes multiply wound cycles.
/// An empty enclosing polygon checks just the polar cycle (solid fill).
pub(crate) fn fan(arcs: &[Arc], p: &[Point]) -> Result<Point> {
    let center: Point = std::array::from_fn(|k| {
        arcs.iter().map(|a| xy(&a.net[0])[k].clone()).sum::<Q>() / q(arcs.len())
    });
    verify_fan(arcs, p, &center)?;
    Ok(center)
}

pub(crate) fn verify_fan(arcs: &[Arc], p: &[Point], center: &Point) -> Result<()> {
    let mut turns = 0;
    for a in arcs {
        let mut earlier = Vec::new();
        for pos in a.net.iter().map(xy) {
            if (0..p.len()).any(|i| planar::orient(&p[i], &p[(i + 1) % p.len()], &pos) <= Q::zero())
            {
                return Err("inner hull not inside stock");
            }
            let v = sub(&pos, center);
            if earlier.iter().any(|u| cross2(u, &v) <= Q::zero()) {
                return Err("uncertified polar sector");
            }
            earlier.push(v);
        }
        if earlier[0][1] <= Q::zero() && earlier.last().unwrap()[1] > Q::zero() {
            turns += 1;
        }
    }
    if turns != 1 {
        return Err("invalid winding");
    }
    Ok(())
}

/// Pair every outer corner to the closest forward ray, comparing angles
/// without trigonometry. No approximate split at an algebraic intersection.
fn corners(ray: &[Point], p: &[Point], center: &Point) -> Result<Vec<usize>> {
    let mut out = Vec::new();
    for a in p {
        let v = sub(a, center);
        let key = |i: &usize| {
            let d = dot(&ray[*i], &v);
            &d * &d / dot(&ray[*i], &ray[*i])
        };
        out.push(
            (0..ray.len())
                .filter(|i| dot(&ray[*i], &v) > Q::zero())
                .max_by_key(key)
                .ok_or("no forward corner ray")?,
        );
    }
    let n = ray.len();
    let steps: Vec<_> = (0..p.len())
        .map(|i| (out[(i + 1) % p.len()] + n - out[i]) % n)
        .collect();
    if steps.contains(&0) || steps.iter().sum::<usize>() != n {
        return Err("incompatible corner matching");
    }
    Ok(out)
}

pub(crate) struct Side {
    pub(crate) edge: usize,
    pub(crate) bounds: [Q; 2],
}
pub(crate) fn match_sides(
    arcs: &[Arc],
    p: &[Point],
    center: &Point,
    uniform: bool,
) -> Result<Vec<Side>> {
    let ray: Vec<_> = arcs.iter().map(|a| sub(&xy(&a.net[0]), center)).collect();
    let starts = corners(&ray, p, center)?;
    let n = arcs.len();
    let mut sides = Vec::new();
    for (i, &j) in starts.iter().enumerate() {
        let len = (starts[(i + 1) % p.len()] + n - j) % n;
        let v = sub(&p[(i + 1) % p.len()], &p[i]);
        let mut a = Q::zero();
        for k in 1..=len {
            let b = if k == len || uniform {
                q(k) / q(len)
            } else {
                let r = &ray[(j + k) % n];
                let x = cross2(r, &v);
                if x.is_zero() {
                    return Err("parallel spoke");
                }
                cross2(r, &sub(center, &p[i])) / x
            };
            if b <= a || b > Q::one() {
                return Err("invalid outer correspondence");
            }
            sides.push(Side {
                edge: i,
                bounds: [a, b.clone()],
            });
            a = b;
        }
    }
    sides.rotate_right(starts[0]);
    Ok(sides)
}

/// Straight extrusion of a certified planar control net; z index fastest.
pub(crate) fn extrude(
    net: &Net,
    degree: [usize; 2],
    h: &Q,
    count: usize,
    proof: Proof,
) -> Vec<Element> {
    (0..count)
        .map(|j| {
            let z = [q(j) * h, (q(j) + q(1) / q(2)) * h, q(j + 1) * h];
            let controls = net
                .iter()
                .flat_map(|[x, y, w]| {
                    z.each_ref()
                        .map(|t| [x.clone(), y.clone(), t * w, w.clone()])
                })
                .collect();
            Element {
                degree: [degree[0], degree[1], 2],
                net: controls,
                proof: proof.clone(),
            }
        })
        .collect()
}

/// F(r,t,z)=((1-r)A(t)+rB(t), z). Elevate the affine radial and axial
/// directions to quadratic exactly; the opening and stock are never sampled.
pub(crate) fn ruled(a: &Net, b: &Net, h: &Q, count: usize, cap: &Q) -> Result<Vec<Element>> {
    let proof = sweep::certify(a, b, h, cap)?;
    let mut rows = Vec::new();
    for i in 0..a.len() {
        rows.push(bezier::elevate(&[a[i].clone(), b[i].clone()], 2)?);
    }
    let mut surface = Vec::new();
    for k in 0..=2 {
        surface.extend(rows.iter().map(|row| row[k].clone()));
    }
    Ok(extrude(&surface, [2, a.len() - 1], h, count, proof))
}

fn construct(
    arcs: &[Arc],
    sides: Vec<Side>,
    p: &[Point],
    req: &Request<'_>,
    station: Option<(usize, &Q)>,
) -> Result<Vec<Sector>> {
    let (n, z) = station.unwrap_or((req.layers, &req.height));
    let h = z / q(n);
    let layer = |a: &Net, b: &Net| -> Result<_> {
        let mut elements = ruled(a, b, &h, n, &req.max_kappa)?;
        if n < req.layers {
            // Same planar map. Certify the upper run at its actual step;
            // axial translation preserves derivatives and all bounds.
            let count = req.layers - n;
            let step = (&req.height - z) / q(count);
            let mut upper = ruled(a, b, &step, count, &req.max_kappa)?;
            for [_, _, wz, w] in upper.iter_mut().flat_map(|e| &mut e.net) {
                *wz += z * &*w;
            }
            elements.extend(upper);
        }
        Ok(elements)
    };
    let mut sectors = Vec::new();
    for (a, side) in arcs.iter().zip(sides) {
        let i = side.edge;
        let [u, v] = side
            .bounds
            .each_ref()
            .map(|t| planar::lerp(&p[i], &p[(i + 1) % p.len()], t));
        let [inner, outer] = sweep::common(&a.net, &u, &v)?;
        let mid = inner
            .iter()
            .zip(&outer)
            .map(|(x, y)| std::array::from_fn(|k| &x[k] + &req.radial_break * (&y[k] - &x[k])))
            .collect();
        let elements = [layer(&inner, &mid)?, layer(&mid, &outer)?];
        sectors.push(Sector {
            rail: a.rail,
            chart: a.chart,
            interval: a.interval.clone(),
            outer_rail: i,
            outer_interval: side.bounds,
            elements,
        });
    }
    verify(&sectors)?;
    Ok(sectors)
}

/// Logical index increments across each pair have opposite induced outward
/// normals. All local tangential axes agree, including at the cyclic seam.
fn verify(sectors: &[Sector]) -> Result<()> {
    for (i, s) in sectors.iter().enumerate() {
        let next = &sectors[(i + 1) % sectors.len()];
        for r in 0..2 {
            for (j, a) in s.elements[r].iter().enumerate() {
                let b = &next.elements[r][j];
                for k in 0..=2 {
                    let end = (k + 1) * (a.degree[1] + 1) * 3;
                    let start = k * (b.degree[1] + 1) * 3;
                    if a.net[end - 3..end] != b.net[start..start + 3] {
                        return Err("angular trace mismatch");
                    }
                }
                let size = (a.degree[1] + 1) * 3;
                if r == 0 && a.net[2 * size..] != s.elements[1][j].net[..size] {
                    return Err("radial trace mismatch");
                }
                if j > 0
                    && a.net
                        .chunks_exact(3)
                        .zip(s.elements[r][j - 1].net.chunks_exact(3))
                        .any(|(x, y)| x[0] != y[2])
                {
                    return Err("axial trace mismatch");
                }
            }
        }
    }
    Ok(())
}

pub fn plan(req: &Request<'_>) -> Result<Mesh> {
    search(req, |_| true, |_| Ok(())).map(|(mesh, ())| mesh)
}

/// A coupled template may impose sector parity, a combined budget and
/// additional proof obligations before any candidate is returned.
pub(crate) fn search<T>(
    req: &Request<'_>,
    admissible: impl Fn(usize) -> bool,
    finish: impl Fn(&[Sector]) -> Result<T>,
) -> Result<(Mesh, T)> {
    search_at(req, None, admissible, finish)
}

/// Optional acceptance test on each complete axial control lattice, after
/// geometric certification but before committing to a correspondence.
pub(crate) type Accept = fn(&[Element]) -> Result<()>;

pub(crate) fn check_columns(sectors: &[Sector], accept: Accept) -> Result<()> {
    for c in sectors.iter().flat_map(|s| &s.elements) {
        accept(c)?;
    }
    Ok(())
}

pub(crate) fn search_at<T>(
    req: &Request<'_>,
    station: Option<(usize, &Q)>,
    admissible: impl Fn(usize) -> bool,
    finish: impl Fn(&[Sector]) -> Result<T>,
) -> Result<(Mesh, T)> {
    if station
        .is_some_and(|(n, z)| n == 0 || n >= req.layers || z <= &Q::zero() || z >= &req.height)
        || req.height <= Q::zero()
        || req.layers == 0
        || req.radial_break <= Q::zero()
        || req.radial_break >= Q::one()
        || req.max_kappa < Q::one()
    {
        return Err("invalid sweep request");
    }
    let stock = rails::plan(req.stock, req.outer, &req.speed_ratio, req.chart_budget)?;
    let hole = rails::plan(req.removal, req.inner, &req.speed_ratio, req.chart_budget)?;
    let polygon = stock_polygon(&stock)?;
    let count: usize = hole.rails.iter().map(|r| r.charts.len()).sum();
    for splits in 2..=8 {
        if req.max_elements / req.layers / 2 / splits < count {
            return Err("annulus element budget");
        }
        if !admissible(count * splits) {
            continue;
        }
        let arcs = arcs(&hole, splits)?;
        let Ok(center) = fan(&arcs, &polygon) else {
            continue;
        };
        for uniform in [false, true] {
            let Ok(sides) = match_sides(&arcs, &polygon, &center, uniform) else {
                continue;
            };
            if let Ok(sectors) = construct(&arcs, sides, &polygon, req, station) {
                let Ok(extra) = finish(&sectors) else {
                    continue;
                };
                return Ok((
                    Mesh {
                        stock,
                        hole,
                        sectors,
                    },
                    extra,
                ));
            }
        }
    }
    Err("no certified annular correspondence within budget")
}
