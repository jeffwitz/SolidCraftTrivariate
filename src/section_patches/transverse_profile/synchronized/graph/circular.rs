//! A single cubic abscissa for the active circular graphs of a strip.
//! Fitting is a proposal only. The angular correspondence, endpoint and
//! radius tests below certify the complete swept profiles in the local frame.
use super::*;

struct Arc {
    center: [Q; 2],
    radius: Q,
    upper: bool,
    ends: [Q; 2],
    range: [Q; 2],
}

impl Arc {
    fn read(b: &Branch, w: &[Q]) -> Option<Self> {
        let (center, radius) = crate::section_patches::geometry::exact_circle(&b.p)?;
        // Positive weights and ordered affine abscissae imply monotonic
        // abscissa by variation diminution. Keep just one semicircle.
        let mut controls: Vec<_> = b.p.iter().map(|h| [&h[0] / &h[2], &h[1] / &h[2]]).collect();
        if b.t[1] < b.t[0] {
            controls.reverse();
        }
        let upper = controls.iter().any(|v| v[1] > center[1]);
        if controls.windows(2).any(|p| p[1][0] < p[0][0])
            || controls
                .iter()
                .any(|v| v[1] != center[1] && (v[1] > center[1]) != upper)
        {
            return None;
        }
        let ends_t = [0, 1].map(|i| b.inverse(&w[i]));
        let forward = b.t[0] < b.t[1];
        if ends_t[0] == ends_t[1]
            || (ends_t[0] < ends_t[1]) != forward
            || (ends_t[0] < b.t[0] && forward)
            || (ends_t[0] > b.t[0] && !forward)
            || (ends_t[1] > b.t[1] && forward)
            || (ends_t[1] < b.t[1] && !forward)
        {
            return None;
        }
        let at = ends_t.each_ref().map(|t| point(&b.p, t));
        let ends = [0, 1].map(|i| {
            let pin = b
                .range
                .iter()
                .position(|v| v == &w[i])
                .and_then(|k| b.pins[k].clone());
            pin.unwrap_or_else(|| mm(real(&at[i][1])))
        });
        let endpoint = Q::new(APPROX.numerator.into(), (20 * APPROX.denominator).into());
        if radius <= &endpoint + &endpoint
            || (0..2).any(|i| {
                let dx = &at[i][0] - &w[i];
                let dy = &at[i][1] - &ends[i];
                &dx * &dx + &dy * &dy > &endpoint * &endpoint
            })
        {
            return None;
        }
        Some(Self {
            center,
            radius,
            upper,
            ends,
            range: [w[0].clone(), w[1].clone()],
        })
    }

    fn ordinate(&self, x: f64) -> f64 {
        let r = real(&self.radius);
        let dx = x - real(&self.center[0]);
        let h = ((r - dx) * (r + dx)).max(0.).sqrt();
        real(&self.center[1]) + if self.upper { h } else { -h }
    }

    // Radial projection is monotone and surjective between the projected
    // endpoints on a fixed semicircle. Its endpoint chords to the original
    // are at most twice the endpoint error. Interpolate the angle correction
    // linearly in angle, hence the maximum corrected chord is at an endpoint.
    // 2/5 radial + 2 * 1/20 endpoint gives a Euclidean error <= APPROX/2.
    fn certify(&self, x: &[Q; 4], y: &[Q; 4]) -> Result<()> {
        let axis = |p: &[Q; 4], c: &Q| B::new([3, 0, 0], p.iter().map(|a| a - c).collect());
        let (u, v) = (axis(x, &self.center[0])?, axis(y, &self.center[1])?);
        if v.values
            .iter()
            .any(|q| !q.is_zero() && q.is_positive() != self.upper)
        {
            return Err(NO);
        }
        let mut spin = u.product(&v.derivative(0)?)?;
        spin.add_signed(&v.product(&u.derivative(0)?)?, -1)?;
        if spin
            .values
            .iter()
            .any(|q| !q.is_zero() && q.is_positive() == self.upper)
            || spin.values.iter().all(Zero::is_zero)
        {
            return Err(NO);
        }
        let mut r = u.product(&u)?;
        r.add_signed(&v.product(&v)?, 1)?;
        let d = Q::new(
            (2 * APPROX.numerator).into(),
            (5 * APPROX.denominator).into(),
        );
        if self.radius <= d {
            return Err(NO);
        }
        let [lo, hi] = [&self.radius - &d, &self.radius + &d].map(|z| &z * &z);
        if !inside(
            &r.values.into_iter().map(|v| [v]).collect::<Vec<_>>(),
            &lo,
            &hi,
            3,
        ) {
            return Err(NO);
        }
        Ok(())
    }
}

fn inside(c: &[[Q; 1]], lo: &Q, hi: &Q, depth: usize) -> bool {
    if c.iter().all(|[v]| v >= lo && v <= hi) {
        return true;
    }
    if depth == 0
        || [&c[0][0], &c[c.len() - 1][0]]
            .iter()
            .any(|v| *v < lo || *v > hi)
    {
        return false;
    }
    let (a, b) = crate::exact::bezier::split(c, &Q::new(1.into(), 2.into()));
    inside(&a, lo, hi, depth - 1) && inside(&b, lo, hi, depth - 1)
}

fn cubic_at(p: &[f64; 4], t: f64) -> f64 {
    let v = 1. - t;
    let [a, b, c, d] = *p;
    (a * v + 3. * b * t) * v * v + (3. * c * v + d * t) * t * t
}
type Span = [f64; 4];

fn initial(arcs: &[Arc], bounds: &[Q; 2], handle: f64) -> (Span, Vec<Span>, [bool; 2]) {
    let [l, h] = bounds.each_ref().map(real);
    let mut x = [l, l, h, h];
    let mut angle = 0.;
    let mut fixed = [false; 2];
    for a in arcs {
        let r = real(&a.radius);
        let x0 = real(&a.center[0]);
        let [u, v] = [l, h].map(|p| ((p - x0) / r).clamp(-1., 1.).acos());
        let delta = (u - v).abs();
        if delta > angle {
            let handle = (4. / 3.) * r * (delta / 4.).tan();
            x[1] = l + handle * u.sin();
            x[2] = h - handle * v.sin();
            angle = delta;
        }
        for i in 0..2 {
            fixed[i] |= (&bounds[i] - &a.center[0]).abs() == a.radius;
        }
    }
    // A pole fixes the common abscissa derivative. A one-quantum
    // handle can force repeated subdivision just to turn a second,
    // regular graph in the correct direction. Reserve part of the
    // existing radial budget here. Certification is unchanged.
    let handle = handle.min((h - l) / 4.);
    if fixed[0] {
        x[1] = l + handle;
    }
    if fixed[1] {
        x[2] = h - handle;
    }
    let y = arcs
        .iter()
        .map(|a| {
            let v = |p: &Q, i| {
                if p == &a.range[i] {
                    real(&a.ends[i])
                } else {
                    a.ordinate(real(p))
                }
            };
            cubic([
                v(&bounds[0], 0),
                a.ordinate(cubic_at(&x, 1. / 3.)),
                a.ordinate(cubic_at(&x, 2. / 3.)),
                v(&bounds[1], 1),
            ])
        })
        .collect();
    (x, y, fixed)
}

fn step(x: &Span, y: &[Span], arcs: &[Arc], fixed: [bool; 2]) -> (f64, Option<Vec<f64>>) {
    let n = 2 + y.len() * 2;
    let mut a = vec![vec![0.; n]; n];
    let mut b = vec![0.; n];
    let mut worst = 0_f64;
    for (j, arc) in arcs.iter().enumerate() {
        let r = real(&arc.radius);
        let [u, v] = arc.center.each_ref().map(real);
        for i in 1..12 {
            let t = i as f64 / 12.;
            let s = 1. - t;
            let (dx, dy) = (cubic_at(x, t) - u, cubic_at(&y[j], t) - v);
            let error = (dx * dx + dy * dy - r * r) / (2. * r);
            worst = worst.max(error.abs());
            let mut row = vec![0.; n];
            for (k, c) in [3. * s * s * t, 3. * s * t * t].into_iter().enumerate() {
                if !fixed[k] {
                    row[k] = c * dx / r;
                }
                row[2 * j + 2 + k] = c * dy / r;
            }
            for l in 0..n {
                b[l] -= row[l] * error;
                for m in 0..n {
                    a[l][m] += row[l] * row[m];
                }
            }
        }
    }
    for i in 0..n {
        a[i][i] += f64::EPSILON;
    }
    (worst, crate::section_patches::offset_fit::solve(a, b))
}

fn propose(arcs: &[Arc], bounds: &[Q; 2], handle: f64) -> (Span, Vec<Span>, f64) {
    let (mut x, mut y, fixed) = initial(arcs, bounds, handle);
    let mut last = f64::INFINITY;
    for _ in 0..12 {
        let (worst, delta) = step(&x, &y, arcs, fixed);
        last = worst;
        if worst <= crate::tolerance::approx_mm() * 3. / 20. {
            break;
        }
        let Some(delta) = delta else {
            break;
        };
        let Some((l, r, h)) = (0..=10).find_map(|k| {
            let h = 2f64.powi(-k);
            let l = x[1] + delta[0] * h;
            let r = x[2] + delta[1] * h;
            (x[0] < l && l < r && r < x[3]).then_some((l, r, h))
        }) else {
            break;
        };
        x[1] = l;
        x[2] = r;
        for (i, u) in y.iter_mut().enumerate() {
            u[1] += h * delta[2 + 2 * i];
            u[2] += h * delta[3 + 2 * i];
        }
    }
    (x, y, last)
}

fn refine(arcs: &[Arc], bounds: [Q; 2], out: &mut Strip, depth: usize, handle: f64) -> Option<()> {
    if depth > 12 || out.x.len() > 768 || bounds[0] >= bounds[1] {
        return None;
    }
    let (trial, rows, error) = propose(arcs, &bounds, handle);
    let mut x = trial.map(mm);
    x[0] = bounds[0].clone();
    x[3] = bounds[1].clone();
    let mut y: Vec<_> = rows.into_iter().map(|u| u.map(mm)).collect();
    for (a, row) in arcs.iter().zip(&mut y) {
        for j in 0..2 {
            if bounds[j] == a.range[j] {
                row[3 * j] = a.ends[j].clone();
            }
        }
    }
    if error <= crate::tolerance::approx_mm() / 2.
        && x.windows(2).all(|p| p[0] < p[1])
        && arcs.iter().zip(&y).all(|(a, v)| a.certify(&x, v).is_ok())
    {
        let skip = usize::from(!out.x.is_empty());
        out.x.extend(x.into_iter().skip(skip));
        for ((_, row), v) in out.walls.iter_mut().flatten().zip(y) {
            if row.last().is_some_and(|last| last != &v[0]) {
                return None;
            }
            row.extend(v.into_iter().skip(skip));
        }
        return Some(());
    }
    let mut m = mm(cubic_at(&trial, 0.5));
    let [l, h] = bounds;
    if m <= l || m >= h {
        m = mm((real(&l) + real(&h)) / 2.);
    }
    refine(arcs, [l, m.clone()], out, depth + 1, handle)?;
    refine(arcs, [m, h], out, depth + 1, handle)
}

pub(in super::super) fn fit<'a>(input: &[Vec<&'a Branch>; 2], w: &[Q]) -> Option<Strip<'a>> {
    if input.iter().all(Vec::is_empty) {
        return None;
    }
    let arcs = input
        .iter()
        .flatten()
        .map(|p| Arc::read(p, w))
        .collect::<Option<Vec<_>>>()?;
    let attempt = |handle| {
        let mut out = Strip {
            x: vec![],
            walls: input
                .each_ref()
                .map(|a| a.iter().map(|b| (*b, vec![])).collect()),
        };
        refine(&arcs, [w[0].clone(), w[1].clone()], &mut out, 0, handle)?;
        Some(out)
    };
    let quantum = QUANTUM.numerator as f64 / QUANTUM.denominator as f64;
    let pole = arcs
        .iter()
        .any(|a| w.iter().any(|x| (x - &a.center[0]).abs() == a.radius));
    if pole {
        // Half of the radial envelope. Failure restarts the previous
        // proposal from an empty strip, including its endpoint pins.
        attempt(crate::tolerance::approx_mm() / 5.).or_else(|| attempt(quantum))
    } else {
        attempt(quantum)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    fn q(v: i64) -> Q {
        Q::from_integer(v.into())
    }

    fn quarter(center: [i64; 2], r: i64, upper: bool, reverse: bool) -> Branch {
        let mut p = [[0, 2, 2], [1, 1, 1], [1, 0, 1]].map(|[a, b, h]| {
            [
                q(center[0] * h + r * a),
                q(center[1] * h + if upper { r * b } else { -r * b }),
                q(h),
            ]
        });
        if reverse {
            p.reverse();
        }
        branches(Vec::from(p), String::new(), None)
            .unwrap()
            .pop()
            .unwrap()
    }

    #[test]
    fn seeded_circles_accept_common_controls_and_reject_interior_drift() {
        let mut seed = 0x5ca7_1d95_u32;
        let mut next = |n: i64| {
            seed = seed.wrapping_mul(1664525).wrapping_add(1013904223);
            i64::from(seed >> 8) % n
        };
        for j in 0..50usize {
            let scale = 1 + next(6);
            let u = next(50) - 25;
            let radii = [(6 + next(6)) * scale, (15 + next(7)) * scale];
            let centers = [[u, next(60) - 30], [u - scale, next(60) - 30]];
            let ends = [q(u), q(u + radii[0])];
            let sources: [Vec<_>; 2] = std::array::from_fn(|i| {
                [false, true]
                    .map(|s| quarter(centers[i], radii[i], s, j & 1 != 0))
                    .into()
            });
            let pairs = sources.each_ref().map(|list| list.iter().collect());
            let row = fit(&pairs, &ends).expect("a single clock exists");
            assert!(row.x.windows(2).all(|p| p[0] < p[1]));
            let last = row.x.len() - 1;
            assert_eq!(row.x[last], ends[1]);
            assert_eq!(
                &row.x[last] - &row.x[last - 1],
                mm(crate::tolerance::approx_mm() / 5.)
            );
            for (i, pair) in row.walls.iter().enumerate() {
                let [h, k] = centers[i].map(|a| a as f64);
                for (arc, y) in pair {
                    let source = Arc::read(arc, &ends).unwrap();
                    for span in (0..row.x.len() - 1).step_by(3) {
                        let x: [Q; 4] = std::array::from_fn(|a| row.x[span + a].clone());
                        let mut v: [Q; 4] = std::array::from_fn(|a| y[span + a].clone());
                        for t in [0., 0.25, 0.5, 0.75, 1.] {
                            let s = cubic_at(&x.each_ref().map(real), t) - h;
                            let z = cubic_at(&v.each_ref().map(real), t) - k;
                            assert!(
                                (s.hypot(z) - radii[i] as f64).abs()
                                    <= crate::tolerance::approx_mm() / 2.
                            );
                        }
                        if span == 0 {
                            v[1] += if source.upper { q(scale) } else { q(-scale) };
                            assert!(source.certify(&x, &v).is_err());
                        }
                    }
                }
            }
        }
    }
}
