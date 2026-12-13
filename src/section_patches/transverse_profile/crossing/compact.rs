use super::*;
use crate::nurbs_body::axial_columns::{connect_columns, AxialRun};
impl Cut {
    pub(super) fn compact(&self) -> Result<Partition> {
        match self.columns(false) {
            Err("rational homogeneous net exceeds i64") => self.columns(true),
            result => result,
        }
    }

    fn columns(&self, compact: bool) -> Result<Partition> {
        let c = [Q::zero(), Q::zero()];
        let mut plan = charts::plan(
            &c,
            &self.radius,
            &[self.stock[0].clone(), self.stock[1].clone()],
            &self.side[0],
            &self.tip,
            compact,
        )?;
        let frame = self.surround(&mut plan)?;
        let mut tagged = vec![];
        let mut reference = vec![];
        let mut columns = BTreeMap::new();
        let [base, roof] = &self.stock[2];

        let lip_start = roof - &self.setback;
        for (ring, band, count) in [
            (true, false, plan.outer.len()),
            (false, false, plan.core.len()),
            (false, true, frame.len()),
        ] {
            for i in 0..count {
                let key = format!(
                    "{}/{}/{i}",
                    self.contour,
                    if band {
                        "collar"
                    } else if ring {
                        "corona"
                    } else {
                        "disk"
                    }
                );
                let cut = if band {
                    frame[i].cut
                } else if ring {
                    plan.outer[i].cut
                } else {
                    plan.core[i].cut
                };
                let block = |id, h: &[Q; 2], lip| {
                    if band {
                        charts::extrude(id, &frame[i], h)
                    } else if ring {
                        charts::ring(
                            id,
                            &plan.outer[i],
                            &c,
                            &self.radius,
                            h,
                            if lip { self.rim } else { charts::Rim::Straight },
                        )
                    } else {
                        charts::extrude(id, &plan.core[i], h)
                    }
                };
                reference.push(block(key.clone(), &[Q::zero(), Q::one()], false)?);
                let top = if band {
                    roof
                } else if ring {
                    &lip_start
                } else {
                    &self.floor
                };
                let mut intervals = vec![];
                let mut start = base;
                if cut {
                    for window in &self.windows {
                        let [lo, hi] = &window.z;
                        if lo >= top {
                            break;
                        }
                        intervals.push((start, lo, false));
                        start = hi;
                    }
                }
                if start < top {
                    intervals.push((start, top, false));
                }
                if ring && &lip_start < roof {
                    intervals.push((&lip_start, roof, true));
                }
                let mut runs = vec![];
                for (j, (lo, hi, lip)) in intervals.into_iter().enumerate() {
                    let height = [lo.clone(), hi.clone()];
                    let id = format!("{key}/run-{j}");
                    tagged.push(Tagged {
                        block: block(id.clone(), &height, lip)?,
                        ring,
                        lip,
                    });
                    runs.push(AxialRun { id, height });
                }
                columns.insert(key, runs);
            }
        }
        let topology = enumerate_faces(&reference)?;
        let links = connect_columns(&topology, &columns)?;
        Ok(Partition {
            tagged,
            exterior: links.exterior,
            interfaces: links.interfaces,
        })
    }
}

impl Cut {
    // At a bounded trim the existing cutter wall is slightly inclined.
    // Split its actual segment, retaining the original anchor and the event.
    pub(super) fn inset(
        &self,
        p: &[Q; 2],
        contacts: &[crate::section_patches::CircleContact; 2],
    ) -> [Q; 2] {
        let Some(w) = &self.collar else {
            return p.clone();
        };
        if p[0] == self.stock[0][0] {
            if let Some(i) = self.side[0].iter().position(|y| y == &p[1]) {
                let e = &contacts[i].point;
                return std::array::from_fn(|k| (&p[k] + &e[k]) / Q::from_integer(2.into()));
            }
        }
        std::array::from_fn(|k| {
            if p[k] == self.stock[k][0] {
                &p[k] + w
            } else if p[k] == self.stock[k][1] {
                &p[k] - w
            } else {
                p[k].clone()
            }
        })
    }

    fn surround(&self, plan: &mut charts::Plan) -> Result<Vec<charts::Core>> {
        let Some(w) = &self.collar else {
            return Ok(vec![]);
        };
        for [lo, hi] in &self.stock[..2] {
            let clearance = &self.radius + &self.setback + w;
            if -lo <= clearance || hi <= &clearance {
                return Err("crossing_collar_clearance");
            }
        }
        let contacts = crate::section_patches::left_circle_contacts(
            &[Q::zero(), Q::zero()],
            &self.radius,
            &self.side[0],
        )?;
        let mut frame = vec![];
        for strip in &mut plan.outer {
            let mut controls = vec![];
            for h in &mut strip.outer {
                let [x, y] = self.inset(&[h[0].clone(), h[1].clone()], &contacts);
                let inside = [x, y, Q::one()];
                controls.extend([inside.clone(), h.clone()]);
                *h = inside;
            }
            let cell = charts::Core {
                degree: [1, 1],
                controls,
                cut: strip.cut,
            };
            let b = charts::extrude(String::new(), &cell, &[Q::zero(), Q::one()])?;
            use crate::section_patches::jacobian3::{verdict, Verdict};
            if !matches!(verdict(b.degrees, &b.controls, &[]), Verdict::Certified) {
                return Err("crossing_collar_fold");
            }
            frame.push(cell);
        }
        Ok(frame)
    }
}
