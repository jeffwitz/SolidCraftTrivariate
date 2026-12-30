//! Consistent surface and body loads on the analysis spans. The area
//! weights used to distribute a force also provide its normalization.
use super::*;

#[derive(Clone, Copy)]
pub enum Load {
    /// MPa, positive inward.
    Pressure(f64),
    /// Uniform global traction in MPa.
    Traction(Vector),
    /// One global resultant in N over the entire selection.
    Force(Vector),
}

pub struct Study {
    /// One disjoint group of boundary records per requested reaction.
    pub fixed: Vec<BTreeSet<usize>>,
    /// Independent surface loads may overlap each other.
    pub loads: Vec<(BTreeSet<usize>, Load)>,
    /// Uniform force per unit volume in N/mm³.
    pub body_force: Vector,
    pub young: f64,
    pub poisson: f64,
    pub spacing: f64,
    pub depth: usize,
    pub order: usize,
}

impl Study {
    pub(super) fn check(&self, count: usize, values: &[Prescription]) -> Result<()> {
        let nonzero = |v: Vector| v.iter().all(|x| x.is_finite()) && v != [0.; 3];
        if values.len() != self.fixed.len()
            || values.iter().any(|row| {
                row.iter().all(Option::is_none) || row.iter().flatten().any(|v| !v.is_finite())
            })
        {
            return Err("invalid support components".into());
        }
        let driven = values.iter().flatten().flatten().any(|v| *v != 0.);
        let mut held = BTreeSet::new();
        if self.fixed.is_empty()
            || self
                .fixed
                .iter()
                .any(|set| set.is_empty() || set.iter().any(|&i| i >= count || !held.insert(i)))
        {
            return Err("missing, overlapping or unknown supports".into());
        }
        if self.body_force.iter().any(|v| !v.is_finite())
            || (!driven && self.loads.is_empty() && !nonzero(self.body_force))
        {
            return Err("missing or invalid body or surface loads".into());
        }
        let blocked: BTreeSet<_> = self
            .fixed
            .iter()
            .zip(values)
            .filter(|(_, row)| row.iter().all(Option::is_some))
            .flat_map(|(set, _)| set.iter().copied())
            .collect();
        for (set, load) in &self.loads {
            let valid = match *load {
                Load::Pressure(p) => p.is_finite() && p != 0.,
                Load::Traction(t) | Load::Force(t) => nonzero(t),
            };
            if !valid
                || set.is_empty()
                || !set.is_disjoint(&blocked)
                || set.last().is_some_and(|&i| i >= count)
            {
                return Err("invalid surface load or conflicting boundary regions".into());
            }
        }
        Ok(())
    }
}

#[derive(Default)]
pub struct Resultant {
    /// N and N mm about the physical origin.
    pub force: Vector,
    pub moment: Vector,
}

#[derive(Default)]
pub(super) struct Surface {
    // Integrated scalar and outward vector areas per raw control.
    pub(super) weights: BTreeMap<usize, (f64, Vector)>,
}

impl Surface {
    pub(super) fn add(
        &mut self,
        axis: usize,
        upper: bool,
        w: f64,
        sample: integrate::Sample,
        offset: usize,
        ids: &[usize],
    ) {
        let n = sample.cof[axis];
        let da = dot(n, n).sqrt() * w;
        let sign = if upper { w } else { -w };
        for (&idx, value) in ids.iter().zip(sample.values) {
            if value != 0. {
                let (area, vector) = self.weights.entry(offset + idx).or_default();
                *area += value * da;
                for d in 0..3 {
                    vector[d] += value * sign * n[d];
                }
            }
        }
    }
}

pub(super) fn scatter(sys: &mut System, row: &Map, force: Vector) {
    for j in 0..3 {
        sys.applied[j] += force[j];
    }
    for &(i, c) in row {
        for j in 0..3 {
            sys.rhs[3 * i + j] += c[j] * force[j];
        }
    }
}

pub(super) fn apply(
    sys: &mut System,
    p: &Study,
    surfaces: &BTreeMap<usize, Surface>,
    rows: &[Map],
    geometry: &[Vec<[f64; 4]>],
) -> Result<Vec<Resultant>> {
    let net: Vec<_> = geometry.iter().flatten().collect();
    let mut resultants = Vec::new();
    for (set, load) in &p.loads {
        let weights = || set.iter().flat_map(|i| &surfaces[i].weights);
        let area: f64 = weights().map(|(_, (a, _))| a).sum();
        if !(area > 0. && area.is_finite()) {
            return Err("invalid loaded area".into());
        }
        let mut result = Resultant::default();
        for (&id, &(a, n)) in weights() {
            let force = match *load {
                Load::Pressure(v) => n.map(|x| -v * x),
                Load::Traction(v) => v.map(|x| x * a),
                Load::Force(v) => v.map(|x| x * (a / area)),
            };
            let [x, y, z, _] = *net[id];
            let moment = cross([x, y, z], force);
            for j in 0..3 {
                result.force[j] += force[j];
                result.moment[j] += moment[j];
            }
            scatter(sys, &rows[id], force);
        }
        sys.load += match *load {
            Load::Pressure(v) => v.abs() * area,
            Load::Traction(v) => dot(v, v).sqrt() * area,
            Load::Force(v) => dot(v, v).sqrt(),
        };
        if !sys.load.is_finite()
            || result
                .force
                .iter()
                .chain(&result.moment)
                .any(|x| !x.is_finite())
        {
            return Err("nonfinite surface load integral".into());
        }
        resultants.push(result);
    }
    Ok(resultants)
}
