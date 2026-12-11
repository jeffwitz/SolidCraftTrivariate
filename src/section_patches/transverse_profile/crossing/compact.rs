use super::*;
use crate::nurbs_body::axial_columns::{connect_columns, AxialRun};
impl Cut {
    pub(super) fn compact(&self) -> Result<Partition> {
        let c = [Q::zero(), Q::zero()];
        let plan = charts::plan(
            &c,
            &self.radius,
            &[self.stock[0].clone(), self.stock[1].clone()],
            &self.side[0],
        )?;
        let mut tagged = vec![];
        let mut reference = vec![];
        let mut columns = BTreeMap::new();
        let [base, roof] = &self.stock[2];
        let [cut_lo, cut_hi] = &self.side[1];
        let lip_start = roof - &self.setback;
        for (ring, count) in [(true, plan.outer.len()), (false, plan.core.len())] {
            for i in 0..count {
                let key = format!(
                    "{}/{}/{i}",
                    self.contour,
                    if ring { "corona" } else { "disk" }
                );
                let cut = if ring {
                    plan.outer[i].cut
                } else {
                    plan.core[i].cut
                };
                let block = |id, h: &[Q; 2], lip| {
                    if ring {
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
                let top = if ring { &lip_start } else { &self.floor };
                let mut intervals = vec![];
                if cut {
                    intervals.push((base, cut_lo, false));
                    if cut_hi < top {
                        intervals.push((cut_hi, top, false));
                    }
                } else {
                    intervals.push((base, top, false));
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
