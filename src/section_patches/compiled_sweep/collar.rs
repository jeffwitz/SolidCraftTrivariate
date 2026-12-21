//! Whole-face transitions. Each vertex of the meridian complex denotes an
//! entire angular curve. The outer one need not even be a circular arc.
use super::*;
use crate::analysis_annulus::q;
use crate::{
    edge_ops::EdgeOperation,
    exact::{bezier, regular},
    section_patches::{
        caps,
        geometry::{exact_circle, H, P},
        jacobian::{circle_clearance, Clearance},
    },
};
use num_traits::Zero;

type Rail = Vec<[Q; 4]>;

// A and C are contact rails. Coordinates are radius increase and depth
// below the land. No projected rail is used on either protected face.
struct Collar {
    inner: Vec<H>,
    outer: Vec<H>,
    center: P,
    radius: Q,
    z: Q,
    h: Q,
    back_h: Q,
    a: Q,
    b: Q,
}
impl Collar {
    fn read(e: &Element, op: EdgeOperation, circle: &mut Option<(P, Q)>) -> Result<Self> {
        let [2, n, 2] = e.degree else {
            return Err("not a ruled cap span");
        };
        let rail = |i: usize| {
            (0..=n)
                .map(|j| {
                    let [x, y, _, w] = &e.net[3 * (i * (n + 1) + j)];
                    [x.clone(), y.clone(), w.clone()]
                })
                .collect::<Vec<_>>()
        };
        let (inner, outer) = (rail(0), rail(2));
        let (center, radius) = exact_circle(&inner).ok_or("rim needs a rational circle")?;
        let pair = (center.clone(), radius.clone());
        if circle.get_or_insert_with(|| pair.clone()) != &pair {
            return Err("not one circular rim");
        }
        let [a, b] = caps::sizes(op)?;
        let height = |i: usize| &e.net[i][2] / &e.net[i][3];
        let z = height(2);
        let h = &z - height(0);
        if b >= h
            || !matches!(
                circle_clearance(&outer, &center, &(&radius + &a)),
                Clearance::Outside
            )
        {
            return Err("rim exceeds local support");
        }
        Ok(Self {
            inner,
            outer,
            center,
            radius,
            z: z.clone(),
            back_h: &z - height(e.net.len() - 3),
            h,
            a,
            b,
        })
    }

    fn ring(&self, x: &Q, y: &Q) -> Rail {
        self.inner
            .iter()
            .map(|[u, v, w]| {
                let radial = |s: &Q, c: &Q| s + x * (s - c * w) / &self.radius;
                [
                    radial(u, &self.center[0]),
                    radial(v, &self.center[1]),
                    (&self.z - y) * w,
                    w.clone(),
                ]
            })
            .collect()
    }
    fn back(&self, depth: &Q) -> Rail {
        self.outer
            .iter()
            .map(|[x, y, w]| [x.clone(), y.clone(), (&self.z - depth) * w, w.clone()])
            .collect()
    }

    fn patches(&self, id: &str, round: bool, guide: usize) -> Result<Vec<NurbsVolume>> {
        let z = Q::zero();
        let r = &self.a;
        let d = self.ring(&z, &self.h);
        let e = self.back(&self.back_h);
        let f = self.back(&z);
        let a = self.ring(&z, &self.b);
        let c = self.ring(r, &z);

        let quad = |i, u, v, w, t| patch(id, i, [u, v, w, t], None);
        if !round {
            let t = match guide {
                0 => q(1) / q(2),
                1 => q(6) / q(11),
                _ => q(5) / q(11),
            };
            let mid = self.ring(&(r * &t), &(&self.b * (q(1) - t)));
            return Ok(vec![quad(0, &d, &e, &mid, &a)?, quad(1, &mid, &e, &f, &c)?]);
        }
        // Quarter circle about (r,r), from (0,r) to (r,0). Unit end
        // weights ensure the transverse connectors are the original lines.
        let arc = [
            [z.clone(), r.clone(), q(1)],
            [z.clone(), z.clone(), q(1)],
            [r * q(2), z.clone(), q(2)],
        ];
        let (left, right) = bezier::split(&arc, &(q(5) / q(12)));
        let curved = |line: &[H]| -> Result<Vec<Rail>> {
            Ok(
                bezier::multiply_linear(line, &line[0][2].recip(), &line[2][2].recip())?
                    .into_iter()
                    .map(|[x, y, w]| {
                        self.ring(&(x / &w), &(y / &w))
                            .into_iter()
                            .map(|p| p.map(|s| s * &w))
                            .collect()
                    })
                    .collect(),
            )
        };
        let l = curved(&left)?;
        let m = &l[3];
        let right = curved(&right)?;
        let s = r * q(3) / q(5);
        // Shared rational guide stations for balanced, deep or broad
        // terminal cells. Never adjust a contact point to make a guide fit.
        let [px, py, tx, ty] = match guide {
            0 => [10, 20, 20, 10],
            1 => [10, 22, 18, 10],
            _ => [11, 18, 22, 10],
        }
        .map(|i| r * q(i) / q(20));
        let p = self.ring(&px, &py);
        let t = self.ring(&tx, &ty);
        let u = self.ring(&s, &s);
        Ok(vec![
            quad(0, &d, &e, &p, &a)?,
            quad(1, &t, &e, &f, &c)?,
            quad(2, &p, &e, &t, &u)?,
            patch(id, 3, [&a, &p, &u, m], Some(&l))?,
            patch(id, 4, [m, &u, &t, &c], Some(&right))?,
        ])
    }
}

/// Corner order 00,10,11,01 in (radial, axial) coordinates. Only the
/// u=0 boundary of a blend strip is curved in the meridian.
fn patch(
    id: &str,
    i: usize,
    [a, b, c, d]: [&Rail; 4],
    arc: Option<&[Rail]>,
) -> Result<NurbsVolume> {
    let degree = [1, a.len() - 1, if arc.is_some() { 3 } else { 1 }];
    let mut net = Vec::new();
    for j in 0..a.len() {
        if let Some(curve) = arc {
            net.extend(curve.iter().map(|s| s[j].clone()));
        } else {
            net.extend([a[j].clone(), d[j].clone()]);
        }
    }
    for j in 0..a.len() {
        net.extend(bezier::elevate(&[b[j].clone(), c[j].clone()], degree[2])?);
    }
    let knots = degree.map(|n| [vec![Ratio::zero(); n + 1], vec![Ratio::one(); n + 1]].concat());
    NurbsVolume::from_exact(
        format!("{id}_rim_{i}"),
        degree,
        knots,
        degree.map(|n| n + 1),
        &net,
    )
    .map_err(|_| "rim lattice outside native storage")
}

pub(super) fn build(
    p: &NurbsVolume,
    e: &Element,
    op: EdgeOperation,
    circle: &mut Option<(P, Q)>,
    guide: usize,
) -> Result<Vec<(NurbsVolume, Proof)>> {
    let collar = Collar::read(e, op, circle)?;
    collar
        .patches(&p.id, matches!(op, EdgeOperation::Fillet { .. }), guide)?
        .into_iter()
        .map(|new| {
            let cert = regular::certify(
                new.degrees,
                &new.controls,
                &q(crate::tolerance::SHARED_MAX_KAPPA),
            )?;
            Ok((new, cert))
        })
        .collect()
}
