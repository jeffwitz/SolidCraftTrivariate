//! Retry the same physical column in the other seven planar frames.
//! Source clocks follow their spans. Reflections also transpose U and V
//! on return so the volume orientation and increasing height are preserved.
use super::*;

#[derive(Clone, Copy)]
struct Frame {
    swap: bool,
    negative: [bool; 2],
}
impl Frame {
    fn apply(&self, p: &mut [Q], inverse: bool) {
        if !inverse && self.swap {
            p.swap(0, 1)
        }
        for (x, neg) in p.iter_mut().zip(self.negative) {
            if neg {
                *x = -&*x;
            }
        }
        if inverse && self.swap {
            p.swap(0, 1)
        }
    }
    fn reflected(&self) -> bool {
        self.swap ^ self.negative[0] ^ self.negative[1]
    }
    fn input(&self, mut sketch: Sketch) -> Result<Sketch> {
        for l in std::iter::once(&mut sketch.outer)
            .chain(sketch.operations.iter_mut().map(|o| &mut o.contour))
        {
            if self.reflected() {
                l.spans.reverse()
            }
            for s in &mut l.spans {
                s.controls = crate::exact::bezier::remove_common_factor(&s.controls);
                for h in &mut s.controls {
                    self.apply(h, false)
                }
                if self.reflected() {
                    s.controls.reverse();
                    if let Some(src) = &mut s.source {
                        src.interval.reverse()
                    }
                }
            }
            if let Some((start, _)) = l.spans.iter().enumerate().min_by_key(|(_, s)| {
                let h = &s.controls[0];
                [&h[0] / &h[2], &h[1] / &h[2]]
            }) {
                l.spans.rotate_left(start)
            }
            l.spans = curved_skeleton::consistent_gauge(std::mem::take(&mut l.spans))?;
        }
        let minimum = |l: &Loop| {
            l.spans
                .iter()
                .map(|s| {
                    let h = &s.controls[0];
                    [&h[0] / &h[2], &h[1] / &h[2]]
                })
                .min()
        };
        sketch.operations.sort_by_key(|op| minimum(&op.contour));
        Ok(sketch)
    }

    fn restore<C: Coefficient + Copy>(
        &self,
        mut out: quality::RefinedSection<C>,
    ) -> Result<quality::RefinedSection<C>> {
        let r = &mut out.report;
        for p in &mut r.design_corners {
            self.apply(p, true)
        }
        for (p, g) in out.body.parents.iter_mut().zip(&mut r.grids) {
            let mut net = Vec::with_capacity(p.controls.len());
            let [u, v, w] = p.shape;
            for k in 0..p.controls.len() {
                let j = if self.reflected() {
                    ((k / w % u) * v + k / w / u) * w + k % w
                } else {
                    k
                };
                let mut h = p.controls[j].map(|x| Q::from_integer(x.into()));
                self.apply(&mut h, true);
                net.push(h);
            }
            if self.reflected() {
                if let Some((name, index)) = &mut r.angular_warning {
                    if *name == p.id {
                        *index = (*index % g.v.len()) * g.u.len() + *index / g.v.len();
                    }
                }
                std::mem::swap(&mut g.u, &mut g.v);
                p.shape.swap(0, 1);
                p.knots.swap(0, 1);
                p.degrees.swap(0, 1);
            }
            *p = p
                .replace_controls_exact(&net)
                .map_err(|e| format!("frame storage: {e:?}"))?;
        }
        if self.reflected() {
            // All internal traces are vertical. Their tangent coordinates
            // remain (horizontal, height) on both sides.
            for link in &mut out.body.interfaces {
                for side in [&mut link.first, &mut link.second] {
                    if side.axis >= 2 {
                        return Err("nonvertical column interface".into());
                    }
                    side.axis = 1 - side.axis;
                }
            }
            for wall in &mut out.body.boundary_regions {
                let region = &mut wall.region;
                if region.axis == 2 {
                    region.domain.swap(0, 1)
                } else {
                    region.axis = 1 - region.axis
                }
            }
        }
        quality::verify(&out.body, r.after, &Q::one())
            .map_err(|e| format!("frame verification: {e:?}"))?;
        Ok(out)
    }
}

pub(super) fn plan<C: Coefficient + Copy>(
    sketch: Sketch,
    align: bool,
    retry: bool,
) -> Result<quality::RefinedSection<C>> {
    let error = match quality::weighted(sketch.clone(), align, true) {
        Ok(a) => return Ok(a),
        Err(e) => format!("{e:?}"),
    };
    if !retry {
        return Err(error);
    }
    recover(sketch, align, error)
}

pub(super) fn recover<C: Coefficient + Copy>(
    sketch: Sketch,
    align: bool,
    error: String,
) -> Result<quality::RefinedSection<C>> {
    if let Some(result) = quality::additional_cuts(&sketch, align) {
        return Ok(result);
    }
    for negative in [[false, false], [true, false], [false, true], [true, true]] {
        for swap in [true, false] {
            if !swap && negative == [false, false] {
                continue;
            }
            let f = Frame { swap, negative };
            let Ok(input) = f.input(sketch.clone()) else {
                continue;
            };
            let attempt = quality::weighted(input, align, true);
            if let Ok(result) = attempt {
                if let Ok(restored) = f.restore(result) {
                    return Ok(restored);
                }
            }
        }
    }
    if !align && error.contains(crate::exact::section_bound::STORAGE_WIDE) {
        if let Some(result) = quality::local_gauge(&sketch) {
            return Ok(result);
        }
    }
    Err(error)
}
