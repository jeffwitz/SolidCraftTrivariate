//! Support predicates on oriented exterior spans. An angular span is a
//! translated minor arc. Membership uses the full homogeneous polynomial.
use super::*;
use crate::{
    bracket::BezierBlock,
    exact::{polynomial as poly, spline_tensor},
};

#[derive(Clone, Debug)]
pub(super) struct Tube {
    pub axis: Point3,
    pub centre: Point3,
    radius: Q, // signed for a bore
}

pub(super) fn xyz(h: &H) -> Point3 {
    from_fn(|i| &h[i] / &h[3])
}
pub(super) fn unit(v: Point3) -> Result<Point3> {
    poly::rational_sqrt(&dot(&v, &v))
        .filter(|x| !x.is_zero())
        .map(|w| mul(&v, &w.recip()))
        .ok_or("non-rational or degenerate support normal")
}

/// A plane predicate only needs an oriented direction. Keep the rational
/// unit vector whenever it exists. Otherwise use a canonical projective
/// representative, independent of the patch area. It is not a distance
/// axis. Metric consumers must check the squared length first.
fn plane_normal(n: Point3) -> Result<Point3> {
    let square = dot(&n, &n);
    if square.is_zero() {
        return Err("degenerate support normal");
    }
    let scale =
        poly::rational_sqrt(&square).unwrap_or_else(|| n.iter().map(Signed::abs).max().unwrap());
    Ok(mul(&n, &scale.recip()))
}

impl Tube {
    pub fn projection(&self, x: &Point3) -> Point3 {
        add(
            &self.centre,
            &mul(&self.axis, &dot(&self.axis, &difference(x, &self.centre))),
        )
    }
    pub fn radial(&self, x: &Point3) -> Point3 {
        difference(x, &self.projection(x))
    }
    pub fn normal(&self, x: &Point3) -> Point3 {
        mul(&self.radial(x), &self.radius.clone().recip())
    }
    pub fn contains(&self, x: &Point3) -> bool {
        let v = self.radial(x);
        dot(&v, &v) == &self.radius * &self.radius
    }

    fn from_rows(a: &[H], b: &[H]) -> Result<Self> {
        let start = xyz(&a[0]);
        let dz = difference(&xyz(&b[0]), &start);
        let axis = unit(dz.clone())?;
        let tangent = difference(&xyz(&a[1]), &start);
        let n = unit(cross(&tangent, &axis))?;
        let d = difference(&xyz(a.last().unwrap()), &start);
        let denom = fraction(-2, 1) * dot(&d, &n);
        if denom.is_zero() {
            return Err("undefined support radius");
        }
        let radius = dot(&d, &d) / denom;
        let centre = difference(&start, &mul(&n, &radius));
        let z = Self {
            axis,
            centre,
            radius,
        };
        if !dot(&tangent, &d).is_positive() || z.radius.is_zero() {
            return Err("not a minor circular span");
        }
        for (u, v) in a.iter().zip(b) {
            if &u[3] * &b[0][3] != &v[3] * &a[0][3]
                || difference(&xyz(v), &xyz(u)) != dz
                || !dot(&z.axis, &difference(&xyz(u), &start)).is_zero()
            {
                return Err("not a translated circular span");
            }
        }
        let power = |i: usize| {
            poly::bernstein_to_power(&a.iter().map(|h| h[i].clone()).collect::<Vec<_>>())
        };
        let w = power(3);
        let mut defect = poly::scale(&poly::mul(&w, &w), &(-&z.radius * &z.radius));
        for i in 0..3 {
            let coord = poly::sub(&power(i), &poly::scale(&w, &z.centre[i]));
            defect = poly::add(&defect, &poly::mul(&coord, &coord));
        }
        if !poly::is_zero(&defect) {
            return Err("non-circular curved support");
        }
        Ok(z)
    }
}

pub(super) fn classify(block: &BezierBlock<Q>, mut q: Face) -> Result<(Point3, Option<Tube>)> {
    let d = block.degrees;
    let axis = |a: usize, b: usize| (a ^ b).trailing_zeros() as usize;
    if d[axis(q[0], q[1])] == 1 {
        q.rotate_left(1);
    }
    let u = axis(q[0], q[1]);
    let v = axis(q[0], q[3]);
    let row = |j| {
        (0..=d[u])
            .map(|i| {
                let mut at = from_fn(|a| d[a] * ((q[0] >> a) & 1));
                at[u] = at[u].abs_diff(i);
                at[v] = at[v].abs_diff(j);
                block.controls[spline_tensor::index(d.map(|x| x + 1), at)].clone()
            })
            .collect::<Vec<H>>()
    };
    let a = row(0);
    let b = row(d[v]);
    if a.iter().chain(&b).any(|h| !h[3].is_positive()) {
        return Err("invalid support weight");
    }
    let start = xyz(&a[0]);
    // Opposite corners are secants, not the oriented coordinate frame.
    // Even on a plane a curved edge can reverse the triangle they form.
    // Positive weights make both first differences positive multiples of
    // the surface tangents. Prove planarity on the entire net below.
    let n = cross(
        &difference(&xyz(&a[1]), &start),
        &difference(&xyz(&row(1)[0]), &start),
    );
    let level = dot(&n, &start);
    if (0..=d[v])
        .flat_map(row)
        .all(|h| dot(&n, &from_fn(|i| h[i].clone())) == &level * &h[3])
    {
        return Ok((plane_normal(n)?, None));
    }
    if d[v] != 1 {
        return Err("non-ruled curved support");
    }
    let tube = Tube::from_rows(&a, &b)?;
    Ok((tube.normal(&start), Some(tube)))
}

impl Stock {
    pub fn new(source: &WideNurbsBody, budget: usize) -> std::result::Result<Self, String> {
        let spans = match crate::nurbs_body::layer_cells(source, budget) {
            Ok(spans) => spans,
            Err(original) => return local_stock(source, budget, &original),
        };
        let view = SharpView::from_spans(source, &spans)?;
        let topology = Complex::build(&view.cells)?;
        let mut normals = Map::new();
        let mut tubes = Map::new();
        for (&f, &id) in &view.regions {
            let c = topology.owners[&f][0];
            let q = topology.cycle[&f].map(|v| view.cells[c].iter().position(|&i| i == v).unwrap());
            let (n, tube) = classify(&spans[c].block, q)?;
            normals.insert(f, n);
            if let Some(mut t) = tube {
                if let Some(first) = tubes
                    .values()
                    .find(|other: &&Tube| dot(&other.axis, &t.axis).abs() == Q::one())
                {
                    t.axis = first.axis.clone();
                }
                tubes.insert(id, t);
            }
        }
        Ok(Self {
            view,
            topology,
            normals,
            tubes,
            bows: Map::new(),
        })
    }

    pub fn tube(&self, f: &Face) -> Option<&Tube> {
        self.tubes.get(&self.view.regions[f])
    }
    pub fn outward(&self, f: &Face, v: usize) -> Point3 {
        self.tube(f).map_or_else(
            || self.normals[f].clone(),
            |t| t.normal(&self.view.points[v]),
        )
    }
    pub fn angular(&self) -> Result<Map<Edge, Tube>> {
        let mut arcs = self.bows.clone();
        for f in self.normals.keys() {
            let Some(t) = self.tube(f) else { continue };
            let mut count = 0;
            for e in rim(self.topology.cycle[f]) {
                let [a, b] = e.map(|v| &self.view.points[v]);
                if t.radial(a) != t.radial(b) {
                    if t.projection(a) != t.projection(b) {
                        return Err("skew cylindrical sides");
                    }
                    count += 1;
                    arcs.insert(e, t.clone());
                }
            }
            if count != 2 {
                return Err("not a cylindrical grid");
            }
        }
        Ok(arcs)
    }
}

/// Lower bound the distance of two *arcs* by the minimum distance
/// between their carrier circles. In projection, they are either nested,
/// externally separated or intersecting. Subtract the axial gap from
/// the squared budget first, then compare the remaining radial lengths
/// without computing any square root.
fn circles_clear(a: &Tube, x: &Point3, b: &Tube, y: &Point3, limit: &Q) -> bool {
    if dot(&a.axis, &b.axis).abs() != Q::one() {
        return false;
    }
    let centers = difference(&a.projection(x), &b.projection(y));
    let height = dot(&a.axis, &centers);
    let axial = &height * &height;
    if &axial > limit {
        return true;
    }
    let left = limit - &axial;
    let offset = dot(&centers, &centers) - axial;
    // sqrt(big) > sqrt(small) + sqrt(left), strictly.
    let clears = |big: &Q, small: &Q| {
        let d = big - small - &left;
        d.is_positive() && &d * &d > fraction(4, 1) * small * &left
    };
    let sum = a.radius.abs() + b.radius.abs();
    let diff = a.radius.abs() - b.radius.abs();
    clears(&offset, &(&sum * &sum)) || clears(&(&diff * &diff), &offset)
}

impl Stock {
    /// A right-angle profile stays inside the box of one measure
    /// along each of three orthogonal directions, including at a mitre.
    /// Use its circumscribed ball. Overlapping bounds are inconclusive.
    pub fn separate(&self, sets: &[FinishSet<'_>]) -> Result<()> {
        let arcs = self.angular()?;
        let axes: Set<_> = self
            .normals
            .values()
            // The interval gap below is a physical distance.
            .filter(|n| dot(n, n).is_one())
            .chain(self.tubes.values().map(|t| &t.axis))
            .collect();
        let bounds = |e: Edge, n: &Point3| {
            if let Some(t) = arcs.get(&key(e)) {
                let c = dot(n, &t.projection(&self.view.points[e[0]]));
                let h = if dot(n, &t.axis).abs() == Q::one() {
                    Q::zero()
                } else {
                    t.radius.abs()
                };
                [&c - &h, c + h]
            } else {
                key(e.map(|v| dot(n, &self.view.points[v])))
            }
        };
        for (i, a) in sets.iter().enumerate() {
            for b in &sets[..i] {
                let r = rational(a.size) + rational(b.size);
                let limit = fraction(3, 1) * &r * &r;
                for &e in a.edges {
                    for &f in b.edges {
                        if let Some((a, b)) = arcs.get(&key(e)).zip(arcs.get(&key(f))) {
                            if circles_clear(
                                a,
                                &self.view.points[e[0]],
                                b,
                                &self.view.points[f[0]],
                                &limit,
                            ) {
                                continue;
                            }
                        }
                        if !axes.iter().any(|n| {
                            let [lo, hi] = bounds(e, n);
                            let [l, h] = bounds(f, n);
                            let gap = (lo - h).max(l - hi);
                            gap.is_positive() && &gap * &gap > limit
                        }) {
                            return Err("edits need ordered resolution on the changed boundary");
                        }
                    }
                }
            }
        }
        Ok(())
    }
}
