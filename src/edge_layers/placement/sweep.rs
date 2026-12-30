//! Angular part of the tensor extension. Transport the same meridian
//! controls around the cylinder. On planar remnants, taper to zero
//! between the two contact lines rather than across the entire face.
use super::{
    profiles::Profiles,
    support::{xyz, Tube},
    tensor::Axis,
    *,
};
use crate::exact::vector::{add_scaled, lerp};

/// Return the cubic homogeneous correction to a straight chord.
fn bow(t: &Tube, mut a: H, mut b: H, grid: &Axis, balanced: bool) -> Result<Vec<H>> {
    let (x, y) = (xyz(&a), xyz(&b));
    let centre = t.projection(&x);
    let (u, v) = (t.radial(&x), t.radial(&y));
    let r2 = dot(&u, &u);
    let turn = dot(&cross(&u, &v), &t.axis);
    if r2 != dot(&v, &v) || turn.is_zero() || centre != t.projection(&y) || a[3] != b[3] {
        return Err("unmatched angular stations");
    }
    let factor = &r2 / (&r2 + dot(&u, &v));
    let weight = fraction(2, 1) * &factor;
    let mid = add(&centre, &mul(&add(&u, &v), &factor));
    let k = if balanced {
        let x = support::unit(u)?;
        let y = support::unit(v)?;
        let (start, end) = if turn.is_negative() {
            (&y, &x)
        } else {
            (&x, &y)
        };
        crate::exact::projective::arc_clock(start, end, &weight)
    } else {
        Q::one()
    };
    let weight = weight * &k * &k;
    let pole = lift(&mid).map(|x| x * &a[3] * &k);
    if turn.is_negative() {
        std::mem::swap(&mut a, &mut b);
    }
    let end = b.clone().map(|k| k * &weight);
    let mut net = bezier::multiply_linear(&[a.clone(), pole, end], &Q::one(), &weight.recip())?;
    if turn.is_negative() {
        net.reverse();
        std::mem::swap(&mut a, &mut b);
    }
    let mut delta = vec![];
    for i in 0..grid.breaks.len() - 1 {
        let curve = bezier::restrict(
            &net,
            &grid.sites[grid.degree * i],
            &grid.sites[grid.degree * (i + 1)],
        )?;
        for h in curve.into_iter().skip(usize::from(!delta.is_empty())) {
            let u = &grid.sites[delta.len()];
            let chord = lerp(&a, &b, u);
            delta.push(from_fn(|k| &h[k] - &chord[k]));
        }
    }
    Ok(delta)
}

/// One tensor build uses a single station denominator, angular map
/// and clock. The ordered edge selects the tube. Include the full
/// homogeneous endpoints, since adjacent meridians may have different
/// radii or weights even on the same pair of angular generators.
pub(super) type Curves = Map<(Edge, usize, Vec<usize>, [H; 2]), Vec<H>>;

pub(super) struct Bow {
    axis: usize,
    vertex: usize,
    base: Vec<H>,
    // Store only the departures from a linear transverse extension.
    sides: Vec<(usize, Vec<Vec<H>>)>,
}

fn meridian(e: Edge, opp: Edge, p: &Profiles) -> Result<Option<[Vec<H>; 2]>> {
    let [l, r] = [0, 1].map(|i| p.arcs.get(&(key([e[i], opp[i]]), e[i])));
    match (l, r) {
        (Some(a), Some(b)) => Ok(Some([a.clone(), b.clone()])),
        (None, None) => Ok(None),
        _ => Err("incomplete angular band"),
    }
}

impl Bow {
    pub fn new(
        c: Cell,
        axis: usize,
        i: usize,
        p: &Profiles,
        axes: &[Axis; 3],
        curves: &mut Curves,
    ) -> Result<Option<Self>> {
        let at = |j| [c[j], c[j | (1 << axis)]];
        let e = at(i);
        let Some(t) = p.angular.get(&key(e)) else {
            return Ok(None);
        };
        let mut sweep = |ends: [H; 2]| -> Result<Vec<H>> {
            let grid = &axes[axis];
            let key = (e, grid.degree, grid.breaks.clone(), ends);
            if let Some(row) = curves.get(&key) {
                return Ok(row.clone());
            }
            let [a, b] = &key.3;
            let row = bow(t, a.clone(), b.clone(), grid, p.rebalanced)?;
            curves.insert(key, row.clone());
            Ok(row)
        };
        let base = sweep(e.map(|v| lift(&p.vertices[v])))?;
        let mut sides = vec![];
        for j in 0..3 {
            if j == axis {
                continue;
            }
            let opp = at(i ^ (1 << j));
            let m = meridian(e, opp, p)?;
            let other = p.angular.contains_key(&key(opp)) && meridian(opp, e, p)?.is_some();
            if m.is_none() && !other {
                continue;
            }
            let mut rows = vec![];
            if let Some([l, r]) = m {
                let l = axes[j].profile(&l)?;
                let r = axes[j].profile(&r)?;
                for (a, b) in l.iter().zip(r.iter()) {
                    rows.push(sweep([a.clone(), b.clone()])?);
                }
            } else {
                rows.push(base.clone());
            }
            let g = &axes[j];
            let upper = i & (1 << j) != 0;
            let first = if rows.len() == 1 {
                Q::zero()
            } else {
                fraction(1, p.denominator)
            };
            let last = if other {
                fraction(p.denominator - 1, p.denominator)
            } else {
                Q::one()
            };
            let mut side = vec![];
            for (order, u) in g.sites.iter().enumerate() {
                let x = if upper { Q::one() - u } else { u.clone() };
                let d = if x <= first {
                    let n = if upper {
                        g.sites.len() - 1 - order
                    } else {
                        order
                    };
                    rows.get(n)
                        .ok_or("missing transverse contact site")?
                        .clone()
                } else {
                    let a = ((last.clone() - &x) / (&last - &first)).max(Q::zero());
                    rows.last()
                        .unwrap()
                        .iter()
                        .map(|h| from_fn(|k| &a * &h[k]))
                        .collect()
                };
                side.push(
                    d.iter()
                        .zip(&base)
                        .map(|(a, b)| from_fn(|k| &a[k] - (Q::one() - &x) * &b[k]))
                        .collect(),
                );
            }
            sides.push((j, side));
        }
        Ok(Some(Self {
            axis,
            vertex: i,
            base,
            sides,
        }))
    }

    pub fn apply(&self, h: &mut H, at: [usize; 3], w: &impl Fn(usize, usize) -> Q) {
        let a = self.axis;
        let s = at[a];
        let f = |j| w(self.vertex, j);
        let k = f((a + 1) % 3) * f((a + 2) % 3);
        add_scaled(h, &self.base[s], &k);
        for (j, delta) in &self.sides {
            let k = f(3 - a - j);
            add_scaled(h, &delta[at[*j]][s], &k);
        }
    }
}
