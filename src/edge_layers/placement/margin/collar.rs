use super::*;

/// Extend the radial displacement to both fixed outer supports, using
/// one affine function per longitudinal interval. The poles are existing
/// stations, so no change of clock or approximation is introduced here.
impl Motion {
    fn bias(&self, x: &Q, limits: &[Q; 2]) -> Q {
        if let Motion::Radial { center, radius } = self {
            let [a, b] = limits;
            let c = &center[0];
            if x < &(c - radius) {
                return (a - x) / (c - radius - a);
            }
            if x > &(c + radius) {
                return (b - x) / (b - c - radius);
            }
            return (x - c) / radius;
        }
        Q::zero()
    }
    fn transverse(&self, z: &Q, l: usize) -> Q {
        match self {
            Motion::Slide(t) => inward(*t),
            Motion::Radial { center, radius } => (z - &center[l]) / radius,
        }
    }
}

impl Grid {
    fn offset(&self, chart: &Chart, k: usize, job: &Job, index: usize) -> Q {
        if chart.rows[k].len() == 2 {
            return Q::zero();
        }
        match chart.cut(k, job.front, index) {
            0 => job.treatment.d.clone(),
            1 | 2 => self.setback(&job.treatment.d),
            _ => Q::zero(),
        }
    }

    pub(super) fn core(&self, src: &Parent, chart: &Chart, strips: &[&Strip]) -> Result<Parent> {
        let shape = [src.shape[0], chart.rows[1].len(), chart.rows[2].len()];
        let mut net = Vec::new();
        for at in spline_tensor::coordinates(shape) {
            let pt = chart.xyz(at);
            let mut u = pt.clone();
            for (&slot, job) in &self.jobs {
                let k = slot.0;
                if chart.rows[k][chart.rank(k, job.front)][at[0]]
                    != self.limits[k][job.front as usize]
                {
                    continue;
                }
                let d = self.offset(chart, k, job, at[k]);
                if d.is_zero() {
                    continue;
                }
                u[0] += &d * job.motion.bias(&pt[0], &self.limits[0]);
                let l = 3 - k;
                if strips
                    .iter()
                    .any(|s| s.slot == slot && at[l] == chart.rank(l, s.upper))
                {
                    u[l] += &d * job.motion.transverse(&pt[l], l);
                }
            }
            net.push(lift(&self.world(&u)));
        }
        let knots = [
            src.knots[0].clone(),
            uniform_bezier_knots(shape[1], 1)?,
            uniform_bezier_knots(shape[2], 1)?,
        ];
        Parent::from_exact(src.id.clone(), src.degrees, knots, shape, &net)
            .map_err(|_| "unrepresentable margin core")
    }

    pub(super) fn rails(&self, treatment: &Treatment) -> Result<[Vec<H>; 2]> {
        let d = &treatment.d;
        let mut inner = profiles::contact(treatment.kind, d)?;
        let m = inner.len() - 1;
        for i in 1..=m {
            let v = d + fraction(i as i64, m as i64) * (&self.reach - d);
            inner.push(lift(&[v, Q::zero(), Q::zero()]));
        }
        let outer = (0..=2 * m)
            .map(|j| {
                let v = fraction((2 * m + j) as i64, (6 * m) as i64) * &self.reach;
                lift(&[v, self.setback(d), Q::zero()])
            })
            .collect();
        Ok([inner, outer])
    }

    /// The one extra layer meets three consecutive rows of the core.
    /// Both end weights of the common profile are one. Keep the entire
    /// return line on the original wall and the opposite line in the core.
    pub(super) fn collar(&self, src: &Parent, chart: &Chart, s: Strip) -> Result<Parent> {
        let k = s.depth;
        let l = 3 - k;
        let job = &self.jobs[&s.slot];
        let [inner, outer] = self.rails(&job.treatment)?;
        let m = (inner.len() - 1) / 2;
        let mut shape = src.shape;
        let mut degrees = src.degrees;
        let mut knots = src.knots.clone();
        shape[k] = inner.len();
        degrees[k] = m;
        knots[k] = uniform_bezier_knots(shape[k], m)?;
        let mut net = Vec::new();
        for at in spline_tensor::coordinates(shape) {
            let j = if job.front { 2 * m - at[k] } else { at[k] };
            let profile = if at[l] == s.upper as usize {
                &inner[j]
            } else {
                &outer[j]
            };
            let mut base = at;
            base[k] = chart.rank(k, job.front);
            base[l] = chart.rank(l, s.upper);
            let mut pt = chart.xyz(base);
            let shift = &profile[1] / &profile[3];
            pt[k] += inward(job.front) * &profile[0] / &profile[3];
            pt[0] += &shift * job.motion.bias(&pt[0], &self.limits[0]);
            pt[l] += &shift * job.motion.transverse(&pt[l], l);
            let mut h = lift(&self.world(&pt));
            for x in &mut h {
                *x *= &profile[3]
            }
            net.push(h);
        }
        Parent::from_exact(
            format!(
                "margin/{k}/{}/{}/{}",
                usize::from(job.front),
                usize::from(s.upper),
                src.id
            ),
            degrees,
            knots,
            shape,
            &net,
        )
        .map_err(|_| "unrepresentable margin layer")
    }
}
