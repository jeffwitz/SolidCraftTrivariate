//! Analysis charts for a planar blind bottom. Extend the annular wall *as an internal
//! interface* below the design floor and fill it with a collar and a disk.
use crate::{
    analysis_annulus::{self as annulus, q, xy, Element, Request, Sector},
    exact::{
        bezier::Q,
        planar::{self, Point},
        speed::Net,
        sweep::{self, Result},
    },
};
use num_traits::{One, ToPrimitive, Zero};

#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Disk {
    /// Sector i meets the high radial side of `collar[i]`.
    pub collar: Vec<Vec<Element>>,
    /// Core k meets the low radial sides of `collar[phase+2k]` and its
    /// successor (indices modulo n), along u=1 and reversed v=1.
    pub core: Vec<Vec<Element>>,
    pub phase: usize,
    pub inset: Q,
}

#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Mesh {
    pub annulus: annulus::Mesh,
    pub floor: Q,
    pub disk: Disk,
}

struct Fill<'a> {
    wall: Vec<Net>,
    center: Point,
    h: &'a Q,
    layers: usize,
    cap: &'a Q,
}

impl Fill<'_> {
    /// Odd nodes in the selected phase are corners, even nodes are side
    /// midpoints. Corner rays inherit the wall order; never accept a gap ≥π.
    fn polygon(&self, phase: usize, inset: &Q) -> Result<Vec<Point>> {
        let n = self.wall.len();
        let mut p: Vec<Point> = self
            .wall
            .iter()
            .map(|w| planar::lerp(&self.center, &xy(&w[0]), inset))
            .collect();
        for i in (phase..n).step_by(2) {
            let (a, b) = (&p[(i + n - 1) % n], &p[(i + 1) % n]);
            if planar::orient(&self.center, a, b) <= Q::zero() {
                return Err("non-star core polygon");
            }
            p[i] = planar::lerp(a, b, &(q(1) / q(2)));
        }
        Ok(p)
    }

    fn construct(&self, phase: usize, inset: Q) -> Result<Disk> {
        let p = self.polygon(phase, &inset)?;
        let n = p.len();
        let mut sides = Vec::new();
        let mut collar = Vec::new();
        for (i, w) in self.wall.iter().enumerate() {
            let a = sweep::aligned_line(w, &p[i], &p[(i + 1) % n])?;
            collar.push(annulus::ruled(&a, w, self.h, self.layers, self.cap)?);
            sides.push(a);
        }
        let mut core = Vec::new();
        let lift = |p: &Point| [p[0].clone(), p[1].clone(), Q::one()];
        for i in (phase..n).step_by(2) {
            let j = (i + 1) % n;
            let c = [
                lift(&self.center),
                lift(&p[(j + 1) % n]),
                lift(&p[i]),
                lift(&p[j]),
            ];
            // Certify the underlying bilinear map; the positive gauge
            // changes homogeneous storage but cancels identically.
            let proof = sweep::certify(&c[..2].to_vec(), &c[2..].to_vec(), self.h, self.cap)?;
            let net = sweep::gauged_quad(&c, &sides[i], &sides[j])?;
            core.push(annulus::extrude(
                &net,
                [sides[i].len() - 1; 2],
                self.h,
                self.layers,
                proof,
            ));
        }
        Ok(Disk {
            collar,
            core,
            phase,
            inset,
        })
    }
}

/// The two tangential directions on a vertical face are edge and height.
/// Compare every coefficient (including the weight), with the declared
/// permutation and reversal. Never match two faces by proximity.
fn edge(e: &Element, axis: usize, high: bool, reverse: bool) -> Vec<&[Q; 4]> {
    let mut trace = Vec::new();
    let d = e.degree[1 - axis];
    let fixed = if high { e.degree[axis] } else { 0 };
    for i in 0..=d {
        let j = if reverse { d - i } else { i };
        let (u, v) = if axis == 0 { (fixed, j) } else { (j, fixed) };
        let a = 3 * (u * (e.degree[1] + 1) + v);
        trace.extend(&e.net[a..a + 3]);
    }
    trace
}

fn verify(disk: &Disk, sectors: Option<&[Sector]>) -> Result<()> {
    let n = disk.collar.len();
    for (i, column) in disk.collar.iter().enumerate() {
        for (z, e) in column.iter().enumerate() {
            if sectors.is_some_and(|s| {
                edge(e, 0, true, false) != edge(&s[i].elements[0][z], 0, false, false)
            }) || edge(e, 1, true, false) != edge(&disk.collar[(i + 1) % n][z], 1, false, false)
            {
                return Err("collar trace mismatch");
            }
        }
    }
    for (k, column) in disk.core.iter().enumerate() {
        let i = disk.phase + 2 * k;
        for (z, e) in column.iter().enumerate() {
            let next = &disk.core[(k + 1) % disk.core.len()][z];
            if edge(e, 0, true, false) != edge(&disk.collar[i][z], 0, false, false)
                || edge(e, 1, true, true) != edge(&disk.collar[(i + 1) % n][z], 0, false, false)
                || edge(e, 0, false, false) != edge(next, 1, false, false)
            {
                return Err("core trace mismatch");
            }
        }
    }
    for column in disk.collar.iter().chain(&disk.core) {
        for pair in column.windows(2) {
            if pair[0]
                .net
                .chunks_exact(3)
                .zip(pair[1].net.chunks_exact(3))
                .any(|(a, b)| a[2] != b[0])
            {
                return Err("disk axial mismatch");
            }
        }
    }
    Ok(())
}

fn finish(sectors: &[Sector], h: &Q, layers: usize, cap: &Q) -> Result<Disk> {
    let mut wall = Vec::new();
    for sector in sectors {
        let e = &sector.elements[0][0];
        let row: Net = e
            .net
            .chunks_exact(3)
            .take(e.degree[1] + 1)
            .map(|p| {
                let [x, y, _, w] = &p[0];
                [x.clone(), y.clone(), w.clone()]
            })
            .collect();
        wall.push(row);
    }
    fill(wall, h, layers, cap, Some(sectors))
}

/// The caller proves polar order and one turn of this very wall, about
/// the mean of its stations. No enclosing annulus for an uncut extrusion.
pub(crate) fn fill(
    wall: Vec<Net>,
    h: &Q,
    layers: usize,
    cap: &Q,
    sectors: Option<&[Sector]>,
) -> Result<Disk> {
    if wall.len() < 6 || wall.len() % 2 != 0 || wall.iter().any(|a| a.len() < 3) {
        return Err("invalid disk boundary");
    }
    let center = std::array::from_fn(|k| {
        wall.iter().map(|w| xy(&w[0])[k].clone()).sum::<Q>() / q(wall.len())
    });
    let fill = Fill {
        wall,
        center,
        h,
        layers,
        cap,
    };
    for inset in [q(1) / q(2), q(1) / q(3), q(2) / q(3)] {
        for phase in 0..2 {
            if let Ok(disk) = fill.construct(phase, inset.clone()) {
                verify(&disk, sectors)?;
                return Ok(disk);
            }
        }
    }
    Err("no certified planar fill")
}

/// Top opening, positive floor z measured from stock base. For this class
/// the supplied axial layer count must put an exact layer break on the floor.
pub fn plan(req: &Request<'_>, floor: &Q) -> Result<Mesh> {
    if req.layers == 0 || floor <= &Q::zero() || floor >= &req.height {
        return Err("invalid floor");
    }
    let h = &req.height / q(req.layers);
    let index = floor / &h;
    if !index.is_integer() {
        return Err("floor between requested layers");
    }
    let layers = index
        .to_integer()
        .to_usize()
        .ok_or("floor index overflow")?;
    plan_at(req, floor, layers, |_| Ok(()))
}

/// Keep a common station on all adjoining columns, but permit different
/// uniform steps above and below this geometric discontinuity.
pub(crate) fn plan_at(
    req: &Request<'_>,
    floor: &Q,
    layers: usize,
    accept: annulus::Accept,
) -> Result<Mesh> {
    if layers == 0 || layers >= req.layers {
        return Err("invalid floor station");
    }
    let h = floor / q(layers);
    let admissible = |n: usize| {
        n >= 6 && n % 2 == 0 && n / 2 <= (req.max_elements - 2 * n * req.layers) / layers / 3
    };
    let (annulus, disk) = annulus::search_at(req, Some((layers, floor)), admissible, |s| {
        annulus::check_columns(s, accept)?;
        let d = finish(s, &h, layers, &req.max_kappa)?;
        d.validate_columns(accept)?;
        Ok(d)
    })?;
    Ok(Mesh {
        annulus,
        floor: floor.clone(),
        disk,
    })
}

impl Disk {
    pub(crate) fn validate_columns(&self, accept: annulus::Accept) -> Result<()> {
        for c in self.collar.iter().chain(&self.core) {
            accept(c)?;
        }
        Ok(())
    }
}
