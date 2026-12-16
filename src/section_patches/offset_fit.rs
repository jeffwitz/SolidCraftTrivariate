//! Certified offset directions of polynomial contour curves (AGENTS §4).
//!
//! The unit normal `n(s)` of a polynomial curve `c(s)` is not polynomial.
//! A cap treatment moves a curved part by `delta d(s)`, where `d` is a
//! polynomial fitted to `n` with prescribed end values (the rounded unit
//! normals of the part's end nodes, shared by every part and cut meeting
//! there). The bound `|d - n| <= eps` is proved exactly: with `L2 = |c'|^2`,
//! `g = d . R c'` (R: rotation towards the material) and `h = d . c'`,
//!
//! - `h^2 <= eta^2 L2` (tangential component at most `eta`),
//! - `(1 - eta)^2 L2 <= g^2 <= (1 + eta)^2 L2` and `g > 0` (normal component
//!   within `eta` of one),
//!
//! are polynomial inequalities on `[0, 1]`, certified by Bernstein
//! coefficients with exact subdivision; then `|d - n|^2 <= 2 eta^2 < eps^2`
//! for `eta = 7 eps / 10`. The moved surface deviates from the ideal offset
//! by at most `delta eps`.

use super::geometry::{affine, H, P};
use crate::exact::bezier::Q;
use num_traits::{One, Signed, ToPrimitive, Zero};

type Result<T> = std::result::Result<T, &'static str>;

/// Dyadic resolution of rounded unit normals.
const NORMAL_BITS: i32 = 14;
/// Dyadic resolution of fitted interior controls.
const CONTROL_BITS: i32 = 12;
/// Halvings allowed when certifying one inequality.
const DEPTH: usize = 12;

fn binomial(n: usize, k: usize) -> Q {
    let mut r = Q::one();
    for i in 0..k {
        r = r * Q::from_integer((n - i).into()) / Q::from_integer((i + 1).into());
    }
    r
}

/// Univariate Bernstein polynomial.
#[derive(Clone)]
struct Poly(Vec<Q>);

impl Poly {
    fn degree(&self) -> usize {
        self.0.len() - 1
    }

    fn elevate(&self, target: usize) -> Poly {
        let mut c = self.0.clone();
        while c.len() - 1 < target {
            let n = c.len();
            let mut next = vec![Q::zero(); n + 1];
            for (i, slot) in next.iter_mut().enumerate() {
                let a = Q::new((i as i64).into(), (n as i64).into());
                if i > 0 {
                    *slot += &a * &c[i - 1];
                }
                if i < n {
                    *slot += (Q::one() - &a) * &c[i];
                }
            }
            c = next;
        }
        Poly(c)
    }

    fn add(&self, other: &Poly, k: &Q) -> Poly {
        let d = self.degree().max(other.degree());
        let (a, b) = (self.elevate(d), other.elevate(d));
        Poly(a.0.iter().zip(&b.0).map(|(x, y)| x + k * y).collect())
    }

    fn mul(&self, other: &Poly) -> Poly {
        let (n, m) = (self.degree(), other.degree());
        let mut c = vec![Q::zero(); n + m + 1];
        for i in 0..=n {
            for j in 0..=m {
                c[i + j] += &self.0[i] * &other.0[j] * binomial(n, i) * binomial(m, j);
            }
        }
        for (k, v) in c.iter_mut().enumerate() {
            *v /= binomial(n + m, k);
        }
        Poly(c)
    }

    fn derivative(&self) -> Poly {
        let n = self.degree();
        let k = Q::from_integer((n as i64).into());
        Poly((0..n).map(|i| (&self.0[i + 1] - &self.0[i]) * &k).collect())
    }

    /// Strictly positive on `[0, 1]`, proved by Bernstein coefficients.
    fn positive(&self, depth: usize) -> bool {
        if self.0.iter().all(|v| v.is_positive()) {
            return true;
        }
        if !self.0[0].is_positive() || !self.0.last().unwrap().is_positive() || depth == 0 {
            return false;
        }
        let half = Q::new(1.into(), 2.into());
        let mut row = self.0.clone();
        let mut left = vec![row[0].clone()];
        let mut right = vec![row[row.len() - 1].clone()];
        while row.len() > 1 {
            row = row.windows(2).map(|w| (&w[0] + &w[1]) * &half).collect();
            left.push(row[0].clone());
            right.push(row[row.len() - 1].clone());
        }
        right.reverse();
        Poly(left).positive(depth - 1) && Poly(right).positive(depth - 1)
    }
}

fn dyadic(v: f64, bits: i32) -> Q {
    let scale = 2f64.powi(bits);
    Q::new(((v * scale).round() as i64).into(), (1i64 << bits).into())
}

fn float(q: &Q) -> f64 {
    q.to_f64().unwrap_or(f64::NAN)
}

/// A miter vector `(n1 + n2) / (1 + n1 . n2)` rounded to the normal grid
/// (joints involving a curve: its exact form would carry the non-dyadic
/// denominator `1 + n1 . n2`; the fitted directions are certified anyway).
pub(crate) fn rounded_miter(n1: &P, n2: &P) -> Option<P> {
    let f = |v: &P| [float(&v[0]), float(&v[1])];
    let (a, b) = (f(n1), f(n2));
    let k = 1.0 + a[0] * b[0] + a[1] * b[1];
    if k.abs() < 1e-9 {
        return None;
    }
    Some([
        dyadic((a[0] + b[0]) / k, NORMAL_BITS),
        dyadic((a[1] + b[1]) / k, NORMAL_BITS),
    ])
}

/// Rounded unit normal towards the material for a tangent direction: the
/// direction is first scaled exactly to unit max-norm, so parallel tangents
/// give the same normal.
pub(crate) fn unit_normal(tangent: &P, material_left: bool) -> Result<P> {
    let m = tangent[0].abs().max(tangent[1].abs());
    if m.is_zero() {
        return Err("cap_treatment_degenerate_tangent");
    }
    let t = [float(&(&tangent[0] / &m)), float(&(&tangent[1] / &m))];
    let l = t[0].hypot(t[1]);
    let n = if material_left {
        [-t[1] / l, t[0] / l]
    } else {
        [t[1] / l, -t[0] / l]
    };
    Ok([dyadic(n[0], NORMAL_BITS), dyadic(n[1], NORMAL_BITS)])
}

/// The polynomial curve of a part (`None` when its weights differ).
fn polynomial(controls: &[H]) -> Option<[Poly; 2]> {
    let w = &controls[0][2];
    controls
        .iter()
        .all(|h| &h[2] == w)
        .then(|| [0, 1].map(|k| Poly(controls.iter().map(|h| &h[k] / w).collect())))
}

/// Offset directions `d` (Bézier controls) of a polynomial part, with the
/// given end values, certified within `eps` of the unit normal.
pub(crate) fn fit(controls: &[H], ends: [&P; 2], material_left: bool, eps: &Q) -> Result<Vec<P>> {
    // A pure function of exact inputs: memoized per thread (the native
    // editor, its reported rebuild and every plan variant fit the same
    // curve parts; the result is identical by construction).
    type Key = (Vec<H>, [P; 2], bool, Q);
    thread_local! {
        static MEMO: std::cell::RefCell<std::collections::HashMap<Key, Result<Vec<P>>>> =
            Default::default();
    }
    let key: Key = (
        controls.to_vec(),
        [ends[0].clone(), ends[1].clone()],
        material_left,
        eps.clone(),
    );
    if let Some(hit) = MEMO.with(|m| m.borrow().get(&key).cloned()) {
        return hit;
    }
    let result = fit_uncached(controls, ends, material_left, eps, false);
    MEMO.with(|m| {
        let mut m = m.borrow_mut();
        if m.len() > 4096 {
            m.clear();
        }
        m.insert(key, result.clone());
    });
    result
}

pub(super) fn fit_uncached(
    controls: &[H],
    ends: [&P; 2],
    material_left: bool,
    eps: &Q,
    turns: bool,
) -> Result<Vec<P>> {
    let c = polynomial(controls).ok_or("cap_treatment_rational_curve_offset_unsupported")?;
    let dc = [c[0].derivative(), c[1].derivative()];
    let eta = eps * Q::new(7.into(), 10.into());
    // Floating unit normal for the fit.
    let normal = |s: f64| -> [f64; 2] {
        let eval = |p: &Poly| {
            let n = p.degree();
            (0..=n)
                .map(|i| {
                    float(&p.0[i])
                        * float(&binomial(n, i))
                        * s.powi(i as i32)
                        * (1.0 - s).powi((n - i) as i32)
                })
                .sum::<f64>()
        };
        let t = [eval(&dc[0]), eval(&dc[1])];
        let l = t[0].hypot(t[1]);
        if material_left {
            [-t[1] / l, t[0] / l]
        } else {
            [t[1] / l, -t[0] / l]
        }
    };
    for degree in [3usize, 4, 5, 6, 7, 9, 11] {
        let mut d = least_squares(degree, ends, &normal)?;
        if turns {
            // At a nearly stationary parameter, a small least-squares
            // error in the handle can reverse an otherwise regular trace.
            // At a horizontal normal the x component is stationary too.
            // Always certify the modified proposal against the entire arc.
            for (i, j, a, b) in [
                (0, 1, 0, 1),
                (degree, degree - 1, controls.len() - 1, controls.len() - 2),
            ] {
                let v = affine(&controls[a]);
                let w = affine(&controls[b]);
                let q = crate::tolerance::QUANTUM;
                if (&v[0] - &w[0]).abs() <= Q::new(q.numerator.into(), q.denominator.into()) {
                    if d[i][0].abs() == Q::one() {
                        d[j][0] = d[i][0].clone();
                    } else {
                        d[j] = d[i].clone();
                    }
                }
            }
        }
        if certify(&d, &dc, material_left, &eta) {
            return Ok(d);
        }
    }
    Err("cap_treatment_offset_approximation_failed")
}

/// Compact only the free handles of a previously fitted polynomial
/// normal. End values are shared with adjacent pieces. Recheck against
/// the ideal normal over the entire interval, without adding tolerances.
pub(super) fn compact_directions(
    controls: &[H],
    material_left: bool,
    directions: &mut [P],
    eps: &Q,
    grid: Option<&Q>,
) -> Result<()> {
    let c = polynomial(controls).ok_or("cap_treatment_rational_curve_offset_unsupported")?;
    if directions.len() != controls.len() || directions.len() < 3 {
        return Err("native_cap_curve_offset_degree");
    }
    for i in 1..directions.len() - 1 {
        let w = grid.unwrap_or(&controls[i][2]);
        for value in &mut directions[i] {
            *value = crate::exact::vector::compact_coordinate(&(&*value * w), w, eps)? / w;
        }
    }
    let dc = [c[0].derivative(), c[1].derivative()];
    let eta = eps * Q::new(7.into(), 10.into());
    if !certify(directions, &dc, material_left, &eta) {
        return Err("cap_treatment_offset_approximation_failed");
    }
    Ok(())
}

fn least_squares(degree: usize, ends: [&P; 2], normal: &dyn Fn(f64) -> [f64; 2]) -> Result<Vec<P>> {
    let m = degree - 1; // unknown interior controls
    let samples = 8 * (degree + 1);
    // Basis values and normals per sample, computed once (the same floats
    // as evaluating them in the accumulation loops).
    let binomials: Vec<f64> = (0..=degree).map(|i| float(&binomial(degree, i))).collect();
    let rows: Vec<(Vec<f64>, [f64; 2])> = (0..=samples)
        .map(|j| {
            let s = j as f64 / samples as f64;
            let basis = (0..=degree)
                .map(|i| binomials[i] * s.powi(i as i32) * (1.0 - s).powi((degree - i) as i32))
                .collect();
            (basis, normal(s))
        })
        .collect();
    let (e0, e1) = (
        [float(&ends[0][0]), float(&ends[0][1])],
        [float(&ends[1][0]), float(&ends[1][1])],
    );
    let mut controls = vec![[0.0f64; 2]; degree + 1];
    controls[0] = e0;
    controls[degree] = e1;
    for k in 0..2 {
        let mut a = vec![vec![0.0f64; m]; m];
        let mut b = vec![0.0f64; m];
        for (basis, normal) in &rows {
            let target = normal[k] - basis[0] * e0[k] - basis[degree] * e1[k];
            for p in 0..m {
                b[p] += basis[p + 1] * target;
                for q in 0..m {
                    a[p][q] += basis[p + 1] * basis[q + 1];
                }
            }
        }
        let x = solve(a, b).ok_or("cap_treatment_offset_fit_singular")?;
        for p in 0..m {
            controls[p + 1][k] = x[p];
        }
    }
    let mut out: Vec<P> = controls
        .iter()
        .map(|c| [dyadic(c[0], CONTROL_BITS), dyadic(c[1], CONTROL_BITS)])
        .collect();
    out[0] = ends[0].clone();
    out[degree] = ends[1].clone();
    Ok(out)
}

fn solve(mut a: Vec<Vec<f64>>, mut b: Vec<f64>) -> Option<Vec<f64>> {
    let n = b.len();
    for i in 0..n {
        let p = (i..n).max_by(|&x, &y| a[x][i].abs().partial_cmp(&a[y][i].abs()).unwrap())?;
        if a[p][i].abs() < 1e-300 {
            return None;
        }
        a.swap(i, p);
        b.swap(i, p);
        for r in i + 1..n {
            let f = a[r][i] / a[i][i];
            for c in i..n {
                a[r][c] -= f * a[i][c];
            }
            b[r] -= f * b[i];
        }
    }
    let mut x = vec![0.0; n];
    for i in (0..n).rev() {
        let s: f64 = (i + 1..n).map(|c| a[i][c] * x[c]).sum();
        x[i] = (b[i] - s) / a[i][i];
    }
    Some(x)
}

/// The exact inequalities of the module documentation.
fn certify(d: &[P], dc: &[Poly; 2], material_left: bool, eta: &Q) -> bool {
    let dx = Poly(d.iter().map(|p| p[0].clone()).collect());
    let dy = Poly(d.iter().map(|p| p[1].clone()).collect());
    // R c' towards the material: left rotation (-y, x) or right (y, -x).
    let (rx, ry) = if material_left {
        (
            dc[1].add(&dc[1], &-Q::from_integer(2.into())),
            dc[0].clone(),
        )
    } else {
        (
            dc[1].clone(),
            dc[0].add(&dc[0], &-Q::from_integer(2.into())),
        )
    };
    let g = dx.mul(&rx).add(&dy.mul(&ry), &Q::one());
    let h = dx.mul(&dc[0]).add(&dy.mul(&dc[1]), &Q::one());
    let l2 = dc[0].mul(&dc[0]).add(&dc[1].mul(&dc[1]), &Q::one());
    let one = Q::one();
    let (lo, hi) = (&(&one - eta) * &(&one - eta), &(&one + eta) * &(&one + eta));
    let g2 = g.mul(&g);
    let h2 = h.mul(&h);
    g.positive(DEPTH)
        && l2.add(&h2, &-(Q::one() / (eta * eta))).positive(DEPTH) // eta^2 L2 - h^2 > 0
        && g2.add(&l2, &-lo.clone()).positive(DEPTH) // g^2 - (1-eta)^2 L2 > 0
        && l2.add(&g2, &-(Q::one() / hi)).positive(DEPTH) // (1+eta)^2 L2 - g^2 > 0
}

/// End node of a part and its tangent direction (towards the part).
pub(crate) fn end_tangents(controls: &[H]) -> [(P, P); 2] {
    let n = controls.len() - 1;
    let (a, a1) = (affine(&controls[0]), affine(&controls[1]));
    let (b, b1) = (affine(&controls[n]), affine(&controls[n - 1]));
    [
        (a.clone(), [&a1[0] - &a[0], &a1[1] - &a[1]]),
        (b.clone(), [&b[0] - &b1[0], &b[1] - &b1[1]]),
    ]
}
