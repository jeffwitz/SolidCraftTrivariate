//! Mechanical boundary conditions on complete horizontal design caps.
use super::*;

pub struct Request {
    pub fixed: String,
    pub loaded: String,
    pub pressure: f64,
}

pub struct Faces {
    pub fixed: BTreeSet<usize>,
    pub loaded: BTreeSet<usize>,
    pub pressure: f64,
}

impl Request {
    // Match exact operation identities. A merged cap is addressable only
    // as a whole, with the entire ordered contributor list.
    pub fn resolve(&self, body: &WideNurbsBody) -> Result<Faces> {
        if !self.pressure.is_finite() || self.pressure <= 0. {
            return Err("expected positive pressure in MPa".into());
        }
        let mut fixed = BTreeSet::new();
        let mut loaded = BTreeSet::new();
        let mut levels = [None, None];
        for w in &body.boundary_regions {
            let r = &w.region;
            if r.axis != 2 {
                continue;
            }
            let key = if let Ok(op) = w.lineage.field("operation_id") {
                op.text()?.to_owned()
            } else {
                w.lineage
                    .field("operation_ids")?
                    .items()?
                    .iter()
                    .map(|x| x.text())
                    .collect::<std::result::Result<Vec<_>, _>>()?
                    .join(",")
            };
            let j = usize::from(r.upper);
            if key != [&self.fixed, &self.loaded][j].as_str() {
                continue;
            }
            let i = body
                .parents
                .iter()
                .position(|v| v.id == r.parent_id)
                .ok_or("lost cap parent")?;
            if !r
                .domain
                .iter()
                .all(|d| q(d[0]) == int(0) && q(d[1]) == int(1))
            {
                return Err("partial cap selection needs a restricted load".into());
            }
            let z = mesh::height(&body.parents[i])?[j].clone();
            if levels[j].replace(z.clone()).is_some_and(|a| a != z) {
                return Err("ambiguous multi-level face".into());
            }
            if !(if r.upper { &mut loaded } else { &mut fixed }).insert(i) {
                return Err("duplicate cap".into());
            }
        }
        if loaded.is_empty() {
            return Err(format!("lost upper pressure group {}", self.loaded).into());
        }
        if fixed.is_empty() {
            return Err(format!("lost lower clamp group {}", self.fixed).into());
        }
        Ok(Faces {
            fixed,
            loaded,
            pressure: self.pressure,
        })
    }
}

impl Faces {
    // One hop across a declared vertical interface, never across a gap
    // or a coincident projection at another height.
    pub fn footprint(&self, body: &WideNurbsBody) -> Result<BTreeSet<usize>> {
        let loaded: BTreeSet<_> = self
            .loaded
            .iter()
            .map(|&i| body.parents[i].id.as_str())
            .collect();
        let mut selected = loaded.clone();
        for link in &body.interfaces {
            let (a, b) = (&link.first, &link.second);
            if a.axis == 2 || b.axis == 2 {
                continue;
            }
            if loaded.contains(a.parent_id.as_str()) {
                selected.insert(&b.parent_id);
            }
            if loaded.contains(b.parent_id.as_str()) {
                selected.insert(&a.parent_id);
            }
        }
        Ok(plan(body, 3, f64::MAX)?
            .iter()
            .enumerate()
            .filter_map(|(i, c)| {
                selected
                    .contains(body.parents[c.parent].id.as_str())
                    .then_some(i)
            })
            .collect())
    }
}
