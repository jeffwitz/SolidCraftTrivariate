//! Surface loads and essential conditions use the global trace coefficients.
//! A shared constrained component has exactly one reaction owner.
use super::*;
use host::Wall;

impl Conditions {
    pub(crate) fn validate(&self, walls: &[Wall], caps: &BTreeSet<Cap>) -> Result<()> {
        for (&s, values) in &self.supports {
            if values.iter().all(Option::is_none) || !values.iter().flatten().all(|v| v.is_finite())
            {
                return Err("invalid prescribed displacement".into());
            }
            match s {
                Surface::Cap(c) if caps.contains(&c) => (),
                Surface::Wall(i) if walls.get(i).is_some_and(|w| w.aligned) => (),
                _ => return Err("support requires complete exterior trace segments".into()),
            }
        }
        if !self.body_force.iter().all(|x| x.is_finite())
            || self.walls.iter().any(|(&i, w)| {
                i >= walls.len()
                    || !w.pressure.is_finite()
                    || !w.traction.iter().all(|x| x.is_finite())
            })
        {
            return Err("unknown wall or nonfinite load".into());
        }
        Ok(())
    }
}

fn norm(v: [f64; 3]) -> f64 {
    v[0].hypot(v[1]).hypot(v[2])
}

impl System {
    pub(super) fn constrain(
        &mut self,
        face: Surface,
        base: usize,
        values: [Option<f64>; 3],
    ) -> Result<()> {
        for (d, v) in values.into_iter().enumerate() {
            if let Some(value) = v {
                let i = base + d;
                if let Some(old) = self.fixed.insert(i, value) {
                    if old != value {
                        return Err("conflicting prescribed displacements on a shared trace".into());
                    }
                } else {
                    self.held.entry(face).or_default().insert(i);
                }
            }
        }
        Ok(())
    }

    pub(super) fn volume_load(
        &mut self,
        offset: usize,
        dz: f64,
        e: &Planar,
        ax: &Axial<4>,
        b: [f64; 3],
    ) {
        if b == [0.; 3] {
            return;
        }
        self.load += norm(b) * e.area * dz;
        for (i, &w) in ax.load.iter().enumerate() {
            for (&p, &a) in e.ids.iter().zip(&e.cap) {
                self.apply(self.nodes[&(offset + i, p)], b.map(|x| x * a * dz * w));
            }
        }
    }

    fn apply(&mut self, j: usize, force: [f64; 3]) {
        for d in 0..3 {
            self.rhs[j + d] += force[d];
            self.applied[d] += force[d];
        }
    }

    pub(super) fn wall_span(
        &mut self,
        offset: usize,
        dz: f64,
        ax: &Axial<4>,
        id: usize,
        wall: &Wall,
        f: &Conditions,
    ) -> Result<()> {
        let face = Surface::Wall(id);
        let bc = f.supports.get(&face);
        let load = f.walls.get(&id);
        if let Some(t) = load {
            self.load += (norm(t.traction) + t.pressure.abs()) * wall.area * dz
                / real(&(&wall.z[1] - &wall.z[0]));
        }
        for (&p, &[ds, x, y]) in &wall.line {
            for (i, &w) in ax.load.iter().enumerate() {
                let j = self.nodes[&(offset + i, p)];
                if let Some(&v) = bc {
                    self.constrain(face, j, v)?;
                }
                if let Some(t) = load {
                    let force = std::array::from_fn(|d| {
                        (ds * t.traction[d] - [x, y, 0.][d] * t.pressure) * w * dz
                    });
                    self.apply(j, force);
                }
            }
        }
        Ok(())
    }

    // Test the six rigid modes on the actual constrained components.
    pub(super) fn restrained(&self, points: &[[f64; 2]], heights: &[f64]) -> Result<()> {
        let held = self
            .nodes
            .iter()
            .filter_map(|(&(z, p), &j)| {
                (0..3)
                    .any(|i| self.fixed.contains_key(&(j + i)))
                    .then(|| ([points[p][0], points[p][1], heights[z]], j))
            })
            .collect::<Vec<_>>();
        let origin = held.first().ok_or("missing support")?.0;
        let size = held
            .iter()
            .map(|(x, _)| norm(std::array::from_fn(|i| x[i] - origin[i])))
            .fold(0., f64::max);
        if !(size > 0.) {
            return Err("insufficient restraint".into());
        }
        let mut basis: Vec<[f64; 6]> = vec![];
        for (p, j) in held {
            let [x, y, z] = std::array::from_fn(|i| (p[i] - origin[i]) / size);
            let rigid = [
                [1., 0., 0., 0., z, -y],
                [0., 1., 0., -z, 0., x],
                [0., 0., 1., y, -x, 0.],
            ];
            for (d, mut row) in rigid.into_iter().enumerate() {
                if !self.fixed.contains_key(&(j + d)) {
                    continue;
                }
                for q in &basis {
                    let dot: f64 = row.iter().zip(q).map(|(a, b)| a * b).sum();
                    for i in 0..6 {
                        row[i] -= dot * q[i];
                    }
                }
                let length = row.iter().map(|v| v * v).sum::<f64>().sqrt();
                if length > f64::EPSILON.sqrt() {
                    basis.push(row.map(|v| v / length));
                }
                if basis.len() == 6 {
                    return Ok(());
                }
            }
        }
        Err("supports leave a rigid motion free".into())
    }
}
