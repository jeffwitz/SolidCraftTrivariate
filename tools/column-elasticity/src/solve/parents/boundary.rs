//! Analysis-local boundary incidence. Parameter rectangles live in the
//! original parent frame, even after degree elevation and knot insertion.
use super::*;

pub type SpanStart = [usize; 3];
pub type Reduction = Vec<(usize, f64)>;

/// One selected design region, indexed by its slot in the active body.
/// Intersect each span with the region domain before integrating.
pub struct FaceTrace {
    pub parent: usize,
    pub region: BoundaryRegion,
    /// First active tensor index of each incident volume span.
    pub spans: Vec<SpanStart>,
    /// Flattened parent-local control indices, last axis fastest.
    pub controls: Vec<usize>,
    /// Loaded faces only. Integrals of R_i and R_i times the outward normal
    /// in square mm, keyed by local control. No tessellation weights.
    pub integrals: BTreeMap<usize, (f64, Vector)>,
}

/// A coefficient can depend on several independent vectors at a partial
/// interface. The first prescribed slots are the support translation slots.
#[cfg_attr(test, derive(Default))]
pub struct BoundaryMap {
    pub traces: BTreeMap<usize, FaceTrace>,
    pub prescribed: usize,
    rows: BTreeMap<(usize, usize), [Reduction; 3]>,
}

impl BoundaryMap {
    pub fn reduction(&self, parent: usize, control: usize) -> Option<&[(usize, f64)]> {
        let rows = self.component_rows(parent, control)?;
        (rows[0] == rows[1] && rows[0] == rows[2]).then_some(rows[0].as_slice())
    }

    /// Independent X, Y, Z restrictions for a partially prescribed face.
    pub fn component_rows(&self, parent: usize, control: usize) -> Option<&[Reduction; 3]> {
        self.rows.get(&(parent, control))
    }

    pub(super) fn build(body: &WideNurbsBody, s: &Space, p: &Study) -> Result<Self> {
        let selected: BTreeSet<_> = p
            .fixed
            .iter()
            .chain(p.loads.iter().map(|(set, _)| set))
            .flatten()
            .copied()
            .collect();
        let mut traces = BTreeMap::new();
        let mut remaining = MAX_TRIPLETS;
        for id in selected {
            let r = &body
                .boundary_regions
                .get(id)
                .ok_or("unknown selected region")?
                .region;
            let parent = *s.ids.get(&r.parent_id).ok_or("unknown boundary parent")?;
            traces.insert(id, trace(parent, &s.patches[parent], r, &mut remaining)?);
        }
        Ok(Self {
            traces,
            prescribed: p.fixed.len(),
            rows: BTreeMap::new(),
        })
    }

    /// Retain the selected rows only. Move each row once, including at a
    /// shared control or where several surface loads overlap.
    pub(super) fn finish(
        &mut self,
        s: &Space,
        rows: &mut [Map],
        surfaces: BTreeMap<usize, loads::Surface>,
    ) -> Result<()> {
        for t in self.traces.values() {
            let offset = s.patches[t.parent].offset;
            for &id in &t.controls {
                self.rows.entry((t.parent, id)).or_insert_with(|| {
                    let terms = std::mem::take(&mut rows[offset + id]);
                    std::array::from_fn(|d| {
                        terms
                            .iter()
                            .filter_map(|(i, w)| (w[d] != 0.).then_some((*i, w[d])))
                            .collect()
                    })
                });
            }
        }
        for (region, surface) in surfaces {
            let t = self.traces.get_mut(&region).ok_or("missing loaded trace")?;
            let offset = s.patches[t.parent].offset;
            if surface.weights.len() != t.controls.len() {
                return Err("loaded trace coverage mismatch".into());
            }
            for ((id, weights), &local) in surface.weights.into_iter().zip(&t.controls) {
                if id != offset + local || !weights.0.is_finite() || weights.0 <= 0. {
                    return Err("invalid control area on loaded trace".into());
                }
                t.integrals.insert(local, weights);
            }
        }
        Ok(())
    }
}

fn trace(parent: usize, a: &Patch, r: &BoundaryRegion, remaining: &mut usize) -> Result<FaceTrace> {
    let [u, v] = tangent_axes(r.axis);
    // Only positive knot intervals with positive intersection count. A
    // touching endpoint cannot pull a coefficient across a support edge.
    let intervals = |axis: usize, j: usize| {
        let [lo, hi] = r.domain[j].map(q);
        let d = a.degrees[axis];
        let k = &a.knots[axis];
        (0..a.shape[axis] - d)
            .filter(|&i| {
                let l = &k[i + d];
                let h = &k[i + d + 1];
                l < h && l < &hi && h > &lo
            })
            .collect::<Vec<_>>()
    };
    let x = intervals(u, 0);
    let y = intervals(v, 1);
    let active = |spans: &[usize], axis: usize| -> Result<_> {
        let first = *spans.first().ok_or("empty selected trace")?;
        let last = *spans.last().ok_or("empty selected trace")?;
        Ok(first..last + a.degrees[axis] + 1)
    };
    let (cx, cy) = (active(&x, u)?, active(&y, v)?);
    let charge = x
        .len()
        .saturating_mul(y.len())
        .saturating_add(cx.len().saturating_mul(cy.len()));
    *remaining = remaining
        .checked_sub(charge)
        .ok_or("boundary transfer budget")?;
    let at = |i, j, n| {
        let mut t = [0; 3];
        t[u] = i;
        t[v] = j;
        t[r.axis] = if r.upper { n - 1 } else { 0 };
        t
    };
    let mut spans = Vec::with_capacity(x.len() * y.len());
    let mut controls = Vec::with_capacity(cx.len() * cy.len());
    for i in x {
        for &j in &y {
            spans.push(at(i, j, a.shape[r.axis] - a.degrees[r.axis]));
        }
    }
    for i in cx {
        for j in cy.clone() {
            controls.push(index(a.shape, at(i, j, a.shape[r.axis])));
        }
    }
    Ok(FaceTrace {
        parent,
        region: r.clone(),
        spans,
        controls,
        integrals: BTreeMap::new(),
    })
}

#[cfg(test)]
mod tests_boundary {
    use super::*;
    use solidcraft_trivariate::constraint_system::Ratio;

    #[test]
    fn seeded_subdomains_match_exhaustive_basis_supports() -> Result<()> {
        // Only exercise the index here. No elasticity or geometry campaign.
        let mut seed = 41_u32;
        let mut next = || {
            seed = seed.wrapping_mul(1664525).wrapping_add(1013904223);
            i128::from(seed >> 16)
        };
        let b = crate::tests::stepped([5, 6, 2], false, 0);
        let mut plan: [BTreeMap<Q, usize>; 3] = Default::default();
        for (i, k) in plan.iter_mut().enumerate() {
            *k = BTreeMap::from([(int(1) / int(4), 1), (int(1) / int(2), i + 1)]);
        }
        let a = grid::patch(&b.parents[0], &plan, 0)?;
        for j in 0..50 {
            let mut r = b.boundary_regions[j % 6].region.clone();
            for interval in &mut r.domain {
                let lo = next() % 16;
                let hi = lo + 1 + next() % (16 - lo);
                *interval = [Ratio::new(lo, 16)?, Ratio::new(hi, 16)?];
            }
            let mut budget = usize::MAX;
            let t = trace(0, &a, &r, &mut budget)?;
            let expected: Vec<_> = coordinates(a.shape)
                .filter(|at| {
                    at[r.axis] == if r.upper { a.shape[r.axis] - 1 } else { 0 }
                        && tangent_axes(r.axis).iter().enumerate().all(|(i, &k)| {
                            let [lo, hi] = r.domain[i].map(q);
                            a.knots[k][at[k]] < hi && a.knots[k][at[k] + a.degrees[k] + 1] > lo
                        })
                })
                .map(|at| index(a.shape, at))
                .collect();
            assert_eq!(t.controls, expected);
            assert_eq!(usize::MAX - budget, t.controls.len() + t.spans.len());
            assert!(trace(0, &a, &r, &mut 0).is_err());
        }
        Ok(())
    }
}
