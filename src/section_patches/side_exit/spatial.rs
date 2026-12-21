//! First-hit partition of an oblique sweep in a box. A vertex in the
//! polar kernel pulls the three exposed edges back to three *rays*.
mod fill;
mod tube;
use super::{
    atlas, crossing, q, rails, ring, validate_pocket_frame, xy, Arc, Certified, Cycle, Entity,
    Exit, PocketFrame, Point, Result, MAX_EXTRACTED_CELLS, Q,
};
use crate::exact::{
    frame::Point3,
    planar::{cross2, sub},
    polynomial,
};
use num_traits::{Signed, Zero};

/// All components are in the sketch frame. Positive depth points inward.
/// The vector need not be normalized. No vertex or face IDs are inputs.
pub struct SpatialRequest<'a> {
    pub stock: &'a str,
    pub removal: &'a str,
    pub frame: &'a PocketFrame,
    pub size: Point3,
    pub direction: Point3,
    pub contour: &'a [Entity<'a>],
}

struct Sweep<'a> {
    req: &'a SpatialRequest<'a>,
    cycle: Cycle,
    v: Point,
    center: Point,
}

impl<'a> Sweep<'a> {
    fn new(req: &'a SpatialRequest<'a>) -> Result<Self> {
        validate_pocket_frame(req.frame)?;
        let [dx, dy, dz] = &req.direction;
        if req.stock.trim().is_empty()
            || req.stock == req.removal
            || req.size.iter().any(|x| x <= &q(0))
            || dz <= &q(0)
            || dx.is_zero()
            || dy.is_zero()
            || req.contour.len() > MAX_EXTRACTED_CELLS / 8
        {
            return Err("invalid spatial stock, direction or contour budget");
        }
        let v = [dx / dz, dy / dz];
        let center = std::array::from_fn(|i| {
            let end = if v[i].is_positive() {
                req.size[i].clone()
            } else {
                q(0)
            };
            end - &v[i] * &req.size[2]
        });
        if (0..2).any(|i| center[i] <= q(0) || center[i] >= req.size[i]) {
            return Err("projected exit vertex outside entry");
        }
        let cycle = rails::plan(req.removal, req.contour, &q(4), 32)?;
        if cycle.rails.iter().map(|r| r.charts.len()).sum::<usize>() > MAX_EXTRACTED_CELLS / 8 {
            return Err("spatial chart budget");
        }
        for h in cycle
            .rails
            .iter()
            .flat_map(|r| &r.charts)
            .flat_map(|c| &c.controls)
        {
            let p = xy(h);
            if (0..2).any(|i| p[i] <= q(0) || p[i] >= req.size[i]) {
                return Err("spatial opening not interior to entry");
            }
        }
        Ok(Self {
            req,
            cycle,
            v,
            center,
        })
    }

    // Signed displacement from the projected vertex towards each wall.
    fn margins(&self, i: usize) -> [Q; 2] {
        let mut d = [-&self.center[i], &self.req.size[i] - &self.center[i]];
        if self.v[i].is_positive() {
            d.reverse()
        }
        d
    }

    /// Invariant coordinates p=(X,Y)-vZ. The three switching rays are
    /// towards the downstream corner and opposite to each lateral drift.
    fn split(&self) -> Result<(Vec<Arc>, Q)> {
        let [x, y] = &self.v;
        let rays = [self.v.clone(), [-x, q(0)], [q(0), -y]];
        // On side i the derivative has Frobenius norm |(v,1)| / |v_i|,
        // an upper bound on the Euclidean stretch. The opposite hit is a
        // translation. Convexity covers every intermediate fraction.
        let lift =
            polynomial::sqrt_enclosure(&(q(1) + x.pow(2) + y.pow(2)), 32)?.1 / x.abs().min(y.abs());
        let mut pieces = vec![];
        let mut error = q(0);
        let mut arcs = ring::arcs(&self.cycle, 1)?;
        let cuts = |a: &Arc| {
            let p = sub(&xy(&a.net[0]), &self.center);
            let r = sub(&xy(a.net.last().unwrap()), &self.center);
            rays.iter()
                .filter(move |d| cross2(&p, d) > q(0) && cross2(d, &r) > q(0))
        };
        if ring::verify_fan(&arcs, &[], &self.center).is_err()
            || arcs.iter().any(|a| cuts(a).count() > 1)
        {
            arcs = ring::arcs(&self.cycle, 2)?;
        }
        // Pairwise angular order excludes extra roots, even for an
        // asymmetric concave profile. One turn is proved on the source.
        ring::verify_fan(&arcs, &[], &self.center)?;
        for a in arcs {
            let mut inside = cuts(&a);
            let Some(ray) = inside.next() else {
                pieces.push(a);
                continue;
            };
            if inside.next().is_some() {
                return Err("multiple active rays in one chart");
            }
            let normal = [-&ray[1], ray[0].clone()];
            let axis = usize::from(normal[1].abs() > normal[0].abs());
            let values: Vec<_> = a
                .net
                .iter()
                .map(|[u, v, w]| cross2(ray, &[u - w * &self.center[0], v - w * &self.center[1]]))
                .collect();
            crossing::split(
                a,
                &values,
                axis,
                &normal[axis],
                &mut pieces,
                |delta, du, a| {
                    let w = &self.req.size[0];
                    let speed = w * polynomial::sqrt_enclosure(
                        &(&self.cycle.rails[a.rail].charts[a.chart].local_speed2[1] / (w * w)),
                        32,
                    )?
                    .1;
                    crossing::accept(
                        &mut error,
                        (delta + speed * (&a.interval[1] - &a.interval[0]).abs() * du) * &lift,
                    )
                },
            )?;
        }
        Ok((pieces, error))
    }

    /// Homothetic inset of the entry rectangle. Bevel the three corners
    /// off the switching rays, so no artificial separator needs to pass
    /// through a stock vertex. The other corner is on the side/side ray.
    fn polygon(&self, inset: &Q) -> Vec<Point> {
        let [x, u] = self.margins(0);
        let [y, v] = self.margins(1);
        let h = q(1) / q(2);
        let mut polygon = vec![
            [x.clone(), y.clone()],
            [&u * &h, y],
            [u.clone(), q(0)],
            [u.clone(), &v * &h],
            [u * h.clone(), v.clone()],
            [q(0), v.clone()],
            [x, v * h],
        ];
        for p in &mut polygon {
            for i in 0..2 {
                p[i] = &self.center[i] + &p[i] * inset;
            }
        }
        if self.v[0].is_positive() != self.v[1].is_positive() {
            polygon.reverse()
        }
        polygon
    }

    fn depth(&self, p: &Point) -> [Q; 3] {
        let h = &self.req.size[2];
        [
            h + (&self.center[0] - &p[0]) / &self.v[0],
            h + (&self.center[1] - &p[1]) / &self.v[1],
            h.clone(),
        ]
    }
}

/// First-hit dispatch in the entry frame. Zero drift along the edge in
/// the existing -X convention is exactly the planar problem. Otherwise
/// require a three-face exit; a failed proof never changes constructor.
pub fn compile_spatial(req: &SpatialRequest<'_>) -> Result<Certified> {
    let [x, y, z] = &req.direction;
    if y.is_zero() && x.is_negative() {
        return super::compile_oblique(&super::Request {
            stock: req.stock,
            removal: req.removal,
            frame: req.frame,
            size: req.size.clone(),
            contour: req.contour,
            slope: -z / x,
        });
    }
    let sweep = Sweep::new(req)?;
    let (pieces, error) = sweep.split()?;
    let mut reason = "no certified spatial correspondence";
    for inset in [q(2) / q(3), q(3) / q(4), q(4) / q(5)] {
        let polygon = sweep.polygon(&inset);
        if ring::verify_fan(&pieces, &polygon, &sweep.center).is_err() {
            continue;
        }
        for splits in 2..=6 {
            let arcs = crossing::subdivide(&pieces, splits)?;
            let Ok(sides) = ring::match_sides(&arcs, &polygon, &sweep.center, true) else {
                continue;
            };
            for layers in [4, 8, 16] {
                if arcs.len() * layers > MAX_EXTRACTED_CELLS {
                    break;
                }
                let mut out = atlas::empty(Exit::AcrossVertex, error.clone());
                if let Err(e) = tube::build(&sweep, &polygon, &arcs, &sides, layers, &mut out) {
                    reason = e;
                    if e != crate::exact::sweep::OBLIQUE_QUALITY {
                        break;
                    }
                    continue;
                }
                fill::build(&sweep, &polygon, &sides, &mut out)?;
                return atlas::finish(out, req.frame);
            }
        }
    }
    Err(reason)
}
