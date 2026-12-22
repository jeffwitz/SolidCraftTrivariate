//! Assemble one tensor parent per chart for the complete station clock.
use super::*;
use crate::{
    incidence::Orientation,
    nurbs_interface::{BoundaryRegion, VolumeInterface},
};

struct Rail {
    degree: usize,
    stations: Vec<Station>,
    knots: Vec<Ratio>,
    segments: Vec<Ratio>,
    qualified: bool,
}
impl Rail {
    fn new(s: &RegularSection, parts: &[Segment]) -> Result<Self> {
        let sizes = rigid::sizes(s);
        let degree = parts
            .iter()
            .map(|p| p.columns.len() - 1)
            .max()
            .ok_or("empty station path")?;
        let mut r = Rail {
            degree,
            stations: vec![],
            knots: vec![Ratio::zero()],
            segments: vec![Ratio::zero()],
            qualified: s.within_limit(),
        };
        let mut breaks = vec![];
        for part in parts {
            let (count, ok) = rigid::partition(part, sizes.as_ref());
            r.qualified &= ok;
            if breaks.last().copied().unwrap_or(0) + count > spline::MAX_EXTRACTED_CELLS {
                return Err("station span budget".into());
            }
            r.append(part, count)?;
            breaks.push((r.stations.len() - 1) / degree);
        }
        let total = *breaks.last().unwrap();
        for i in 0..=total {
            let t = Ratio::new(i as i128, total as i128)?;
            r.knots.extend(std::iter::repeat_n(t, degree));
            if breaks.binary_search(&i).is_ok() {
                r.segments.push(t)
            }
        }
        r.knots.push(Ratio::one());
        Ok(r)
    }
    fn append(&mut self, part: &Segment, count: usize) -> Result<()> {
        let mut c = bezier::elevate(&part.columns, self.degree)?;
        // A single gauge change per segment, never per control. End stations
        // must agree homogeneously before sharing a control at the C0 knot.
        if let Some(last) = self.stations.last() {
            let factor = &last[11] / &c[0][11];
            for x in c.iter_mut().flatten() {
                *x *= &factor
            }
            if c[0] != *last {
                return Err("discontinuous station law".into());
            }
        }
        let at = |i: usize| Q::new(i.into(), count.into());
        for i in 0..count {
            let piece = bezier::restrict(&c, &at(i), &at(i + 1))?;
            self.stations
                .extend_from_slice(&piece[usize::from(!self.stations.is_empty())..]);
        }
        Ok(())
    }
}
fn apply(m: &Station, h: &[i64; 4]) -> [Q; 4] {
    from_fn(|i| &m[i] * n(h[0]) + &m[i + 4] * n(h[1]) + &m[i + 8] * n(h[3]))
}
fn seam(body: &mut NurbsBody) -> Result<()> {
    body.boundary_regions.retain(|b| b.region.axis != 2);
    for p in &body.parents {
        let first = BoundaryRegion::whole(p, 2, true).map_err(|_| "station seam domain")?;
        let mut second = first.clone();
        second.upper = false;
        body.interfaces.push(VolumeInterface {
            first,
            second,
            orientation: Orientation {
                swap: false,
                flip_first: false,
                flip_second: false,
            },
        });
    }
    Ok(())
}
pub(super) fn lift(section: &RegularSection, parts: &[Segment], closed: bool) -> Result<Solid> {
    let r = Rail::new(section, parts)?;
    let mut body = section.unit_prism().clone();
    for p in &mut body.parents {
        let count = p.controls.len() / 2 * r.stations.len();
        if count > spline::MAX_CONTROLS {
            return Err("station control budget".into());
        }
        let net = p
            .controls
            .chunks_exact(2)
            .flat_map(|h| r.stations.iter().map(move |m| apply(m, &h[0])))
            .collect::<Vec<_>>();
        p.controls = encode_homogeneous_q(&net)?;
        p.degrees[2] = r.degree;
        p.shape[2] = r.stations.len();
        p.knots[2] = r.knots.clone();
    }
    if closed {
        seam(&mut body)?
    }
    body.validate_structure()?;
    body.validate_interface_orientation()?;
    Ok(Solid {
        matrix_error_mm: Q::zero(),
        body,
        segment_knots: r.segments,
        quality: if r.qualified {
            Quality::Certified
        } else {
            Quality::Indeterminate
        },
    })
}
