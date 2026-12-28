//! Analysis quadrature and boundary witnesses in millimetres. No tessellation loads.
use super::*;

#[derive(Default, Debug)]
pub struct Section {
    pub area: f64,
    pub first: [f64; 2],
}

pub struct Measures {
    pub(super) locations: Vec<(usize, usize, [f64; 2])>,
    pub walls: Vec<Wall>,
    pub volume: f64,
    pub sections: BTreeMap<usize, Section>,
    /// Samples from exposed design regions only, including partial side walls.
    pub boundary: Vec<[f64; 3]>,
}

impl Measures {
    pub(super) fn from_assembly(body: &WideNurbsBody, assembly: &solve::Assembly) -> Result<Self> {
        let mut m = Self {
            volume: 0.,
            walls: vec![],
            locations: vec![],
            sections: BTreeMap::new(),
            boundary: vec![],
        };
        for (i, ((cell, p), patch)) in assembly
            .cells
            .iter()
            .zip(&assembly.planar)
            .zip(&assembly.patches)
            .enumerate()
        {
            let section = m.sections.entry(cell.parent).or_default();
            section.area += p.area;
            for (&id, &area) in p.ids.iter().zip(&p.cap) {
                for d in 0..2 {
                    section.first[d] += area * assembly.points[id][d];
                }
            }
            m.volume += p.area * real(&(&cell.z[1] - &cell.z[0]));
            for w in &body.boundary_regions {
                let r = &w.region;
                if r.parent_id != body.parents[cell.parent].id {
                    continue;
                }
                let edge = usize::from(r.upper);
                let mut uv = [[0., 1.]; 2];
                let zs = if r.axis == 2 {
                    vec![real(&cell.z[edge])]
                } else {
                    if cell.uv[r.axis][edge] != int(edge as i128) {
                        continue;
                    }
                    let along = &cell.uv[1 - r.axis];
                    let [a, b] = r.domain[0].map(q);
                    let lo = a.max(along[0].clone());
                    let hi = b.min(along[1].clone());
                    if hi <= lo {
                        continue;
                    }
                    uv[r.axis] = [edge as f64; 2];
                    uv[1 - r.axis] = [lo, hi].map(|x| real(&local(along, &x)));
                    let z = r.domain[1].map(|z| mix(&cell.z, &q(z)));
                    let [l, h] = z.each_ref().map(real);
                    let op = w
                        .lineage
                        .field("operation_id")
                        .ok()
                        .and_then(|v| v.text().ok())
                        .map(str::to_owned);
                    m.locations.push((i, 2 * r.axis + edge, uv[1 - r.axis]));
                    m.walls.push(Wall::integrate(
                        patch,
                        op,
                        r.axis,
                        r.upper,
                        uv[1 - r.axis],
                        z,
                    )?);
                    vec![l, (l + h) / 2., h]
                };
                // Sample caps at corners and centre, and the exposed profile more
                // densely along curved walls. This is a geometric cross-check only.
                let samples = |[l, h]: [f64; 2]| {
                    let n = if l == h {
                        0
                    } else if r.axis == 2 {
                        2
                    } else {
                        16
                    };
                    (0..=n).map(move |i| l + (h - l) * f64::from(i) / f64::from(n.max(1)))
                };
                for u in samples(uv[0]) {
                    for v in samples(uv[1]) {
                        let [x, y] = patch.sample([u, v])?.xy;
                        m.boundary.extend(zs.iter().map(|&z| [x, y, z]));
                    }
                }
            }
        }
        if m.boundary.is_empty() || !m.volume.is_finite() || m.volume <= 0. {
            return Err("invalid column measures".into());
        }
        Ok(m)
    }
}
