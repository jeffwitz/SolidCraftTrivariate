//! Offline mitered perimeter round of rectangular sketch stock.
use crate::{
    analysis_annulus::{q, Element, Proof},
    exact::{
        bezier::{self, Q},
        speed::Net,
        sweep::{self, Result},
    },
};
use num_traits::{One, ToPrimitive, Zero};

/// The centre of the bottom rectangle is the local origin. Four wall
/// identities are in clockwise order, starting at the positive v side.
pub struct Request<'a> {
    pub stock: &'a str,
    pub treatment: &'a str,
    pub walls: [&'a str; 4],
    pub lengths: [Q; 3],
    pub radius: Q,
    pub max_elements: usize,
    pub max_kappa: Q,
}
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum Location {
    Core([usize; 3]),
    // The meridian strip index counts two strips per lower level, then
    // the two arc pieces followed by their common centre quad.
    Rim {
        side: usize,
        interval: usize,
        strip: usize,
    },
}
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Mesh {
    pub stock: String,
    pub treatment: String,
    pub walls: [String; 4],
    pub counts: [usize; 3],
    pub cells: Vec<(Location, Element)>,
}
struct Patch {
    net: Net,
    proof: Proof,
}
struct Span<'a> {
    lo: Q,
    hi: Q,
    cap: &'a Q,
}
impl Span<'_> {
    fn check(&self, a: &Net, b: &Net) -> Result<Proof> {
        sweep::certify_span(a, b, &self.lo, self.cap, Some(&self.hi))
    }
    fn ruled(&self, a: &Net, b: &Net) -> Result<Patch> {
        let proof = self.check(a, b)?;
        let aa = bezier::elevate(a, 4)?;
        let bb = bezier::elevate(b, 4)?;
        let rows = (0..=4)
            .map(|i| bezier::elevate(&[aa[i].clone(), bb[i].clone()], 4))
            .collect::<Result<Vec<_>>>()?;
        let mut net = Vec::new();
        for i in 0..=4 {
            net.extend(rows.iter().map(|row| row[i].clone()));
        }
        Ok(Patch { net, proof })
    }
    fn disk(&self, r: &Q) -> Result<[Patch; 3]> {
        let half = r / q(2);
        let j = r * q(2) / q(5);
        let a = [half.clone(), Q::zero()];
        let b = [j.clone(), j];
        let c = [Q::zero(), half];
        let arc = [
            [r.clone(), Q::zero(), Q::one()],
            [r.clone(), r.clone(), Q::one()],
            [Q::zero(), r * q(2), q(2)],
        ];
        let (left, right) = bezier::split(&arc, &(q(1) / q(2)));
        let [x, u] = sweep::common(&left, &a, &b)?;
        let [y, v] = sweep::common(&right, &b, &c)?;
        let lift = |[x, y]: [Q; 2]| [x, y, Q::one()];
        let corners = [lift([Q::zero(), Q::zero()]), lift(c), lift(a), lift(b)];
        let proof = self.check(&corners[..2].to_vec(), &corners[2..].to_vec())?;
        let net = sweep::gauged_quad(&corners, &u, &v)?;
        Ok([
            self.ruled(&u, &x)?,
            self.ruled(&v, &y)?,
            Patch { net, proof },
        ])
    }
    fn section(&self, r: &Q, h: &Q, n: usize) -> Result<Vec<Patch>> {
        let mut out = Vec::new();
        for z in 0..n {
            let line = |i: usize| {
                (z..=z + 1)
                    .map(|k| [r * q(i) / q(2), h * q(k) / q(n) - h, Q::one()])
                    .collect::<Net>()
            };
            for i in 0..2 {
                out.push(self.ruled(&line(i), &line(i + 1))?);
            }
        }
        out.extend(self.disk(r)?);
        Ok(out)
    }
}
fn rim(p: &Patch, side: usize, i: usize, n: usize, half: &[Q; 2], height: &Q) -> Element {
    let mut net = Vec::new();
    for [r, z, w] in &p.net {
        let normal = &half[1 - side % 2] * w + r;
        let span = &half[side % 2] * w + r;
        for k in 0..=2 {
            let t = &span * (q(2 * i + k) / q(n) - Q::one());
            let d = normal.clone();
            let [x, y] = match side {
                0 => [t, d],
                1 => [d, -t],
                2 => [-t, -d],
                _ => [-d, t],
            };
            net.push([x, y, height * w + z, w.clone()]);
        }
    }
    Element {
        degree: [4, 4, 2],
        net,
        proof: p.proof.clone(),
    }
}
fn core(
    half: &[Q; 2],
    height: &Q,
    r: &Q,
    counts: [usize; 3],
    cap: &Q,
) -> Result<Vec<(Location, Element)>> {
    let [nx, ny, nz] = counts;
    let dx = q(2) * &half[0] / q(nx);
    let dy = q(2) * &half[1] / q(ny);
    let mut cells = Vec::new();
    for z in 0..nz + 2 {
        let dz = if z < nz { height / q(nz) } else { r / q(2) };
        let base = if z < nz {
            &dz * q(z)
        } else {
            height + &dz * q(z - nz)
        };
        let a = dx.clone().min(dy.clone()).min(dz.clone());
        let k = dx.clone().max(dy.clone()).max(dz.clone()) / a;
        if &k > cap {
            return Err("core quality");
        }
        let proof = Proof {
            det_lower: &dx * &dy * &dz,
            kappa2_squared_upper: &k * &k,
            leaves: 1,
        };
        for i in 0..nx {
            for j in 0..ny {
                let mut net = Vec::new();
                for u in 0..=2 {
                    for v in 0..=2 {
                        for w in 0..=4 {
                            net.push([
                                &dx * q(2 * i + u) / q(2) - &half[0],
                                &dy * q(2 * j + v) / q(2) - &half[1],
                                &base + &dz * q(w) / q(4),
                                Q::one(),
                            ]);
                        }
                    }
                }
                cells.push((
                    Location::Core([i, j, z]),
                    Element {
                        degree: [2, 2, 4],
                        net,
                        proof: proof.clone(),
                    },
                ));
            }
        }
    }
    Ok(cells)
}
/// Construct a whole perimeter miter, never a partial selection or a ball corner.
pub fn plan(req: &Request<'_>) -> Result<Mesh> {
    let r = &req.radius;
    let [a, b, h] = &req.lengths;
    let mut ids = std::collections::BTreeSet::new();
    if req.stock.trim().is_empty()
        || req.treatment.trim().is_empty()
        || req
            .walls
            .iter()
            .any(|id| id.trim().is_empty() || !ids.insert(id))
        || r <= &Q::zero()
        || h <= r
        || a <= &(r * q(2))
        || b <= &(r * q(2))
    {
        return Err("invalid mitered stock");
    }
    let half = [a / q(2) - r, b / q(2) - r];
    let base = h - r;
    let count = |v: Q| {
        v.ceil()
            .to_integer()
            .to_usize()
            .ok_or("stock count overflow")
    };
    let counts = [
        count(&half[0] / r)?,
        count(&half[1] / r)?,
        count(&base / (r * q(2)))?,
    ];
    let [x, y, z] = counts.map(q);
    let total = &x * &y * (&z + q(2)) + q(2) * (&x + &y) * (q(2) * &z + q(3));
    if total > q(req.max_elements) {
        return Err("stock element budget");
    }
    let mut cells = core(&half, &base, r, counts, &req.max_kappa)?;
    for axis in 0..2 {
        let n = counts[axis];
        let span = Span {
            lo: q(2) * &half[axis] / q(n),
            hi: q(2) * (&half[axis] + r) / q(n),
            cap: &req.max_kappa,
        };
        let patches = span.section(r, &base, counts[2])?;
        for side in [axis, axis + 2] {
            for interval in 0..n {
                for (strip, p) in patches.iter().enumerate() {
                    cells.push((
                        Location::Rim {
                            side,
                            interval,
                            strip,
                        },
                        rim(p, side, interval, n, &half, &base),
                    ));
                }
            }
        }
    }
    Ok(Mesh {
        stock: req.stock.into(),
        treatment: req.treatment.into(),
        walls: req.walls.map(String::from),
        counts,
        cells,
    })
}
