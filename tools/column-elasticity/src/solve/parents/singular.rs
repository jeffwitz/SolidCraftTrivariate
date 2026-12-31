//! Cubature support on an isolated vertex or an extruded closing angle.
//! Match exact refined span bounds before converting coordinates to f64.
use super::*;

#[derive(Clone, Copy, Debug)]
pub(super) enum ZeroSet {
    Vertex([bool; 3]),
    Rail { along: usize, upper: [bool; 3] },
}

impl ZeroSet {
    pub(super) fn sectors(self) -> usize {
        match self {
            Self::Vertex(_) => 3,
            Self::Rail { .. } => 2,
        }
    }

    pub(super) fn weight(self, w: f64, r: f64) -> f64 {
        // Preserve the established multiplication order at a vertex.
        match self {
            Self::Vertex(_) => w * r * r,
            Self::Rail { .. } => w * r,
        }
    }

    /// Map the unit cube onto one of three pyramids or two triangular
    /// prisms. The density O(1/r) is multiplied by r² or r respectively.
    pub(super) fn map(self, sector: usize, r: f64, s: f64, t: f64) -> ([bool; 3], Vector) {
        match self {
            Self::Vertex(upper) => {
                let d = std::array::from_fn(|i| [r, r * s, r * t][(i + 3 - sector) % 3]);
                (upper, d)
            }
            Self::Rail { along, upper } => {
                let mut d = [t; 3];
                d[(along + 1 + sector) % 3] = r;
                d[(along + 2 - sector) % 3] = r * s;
                (upper, d)
            }
        }
    }
}

pub(super) fn local(
    cert: &ContactSpans,
    parent: &str,
    degrees: [usize; 3],
    start: [usize; 3],
    grid: &[Vec<Q>; 3],
) -> Result<Option<ZeroSet>> {
    let edge = |a: usize, high: bool| &grid[a][start[a] + degrees[a] + usize::from(high)];
    let mut located = None;
    let mut register = |zero| -> Result<()> {
        if located.replace(zero).is_some() {
            return Err("multiple contact sets on one analysis span".into());
        }
        Ok(())
    };
    for v in cert.vertices.iter().filter(|v| v.parent == parent) {
        let upper = std::array::from_fn(|a| v.point[a] == v.domain[a][1]);
        if (0..3).all(|a| edge(a, upper[a]) == &q(v.point[a])) {
            register(ZeroSet::Vertex(upper))?;
        }
    }
    for line in cert.rails.iter().filter(|v| v.parent == parent) {
        let axis = line.axis;
        let upper = std::array::from_fn(|a| a != axis && line.ends[0][a] == line.domain[a][1]);
        if !(0..3).all(|a| a == axis || edge(a, upper[a]) == &q(line.ends[0][a])) {
            continue;
        }
        let [lo, hi] = line.domain[axis].map(q);
        let (u, v) = (edge(axis, false), edge(axis, true));
        if u >= &hi || v <= &lo {
            continue;
        }
        if u < &lo || v > &hi {
            return Err("analysis crosses a contact endpoint".into());
        }
        register(ZeroSet::Rail { along: axis, upper })?;
    }
    Ok(located)
}

pub(super) fn numeric(line: &SimpleRail) -> [Vector; 2] {
    line.ends.map(|xyz| xyz.map(|r| real(&q(r))))
}

/// The physical and parent-space segments share a linear parameter
/// because the certificate proves an extrusion with unit axial degree
/// and identical weights on both planes.
pub(super) struct Segment {
    pub parent: usize,
    pub ends: [Vector; 2],
    pub image: [Vector; 2],
    pub extent: Vector,
}

impl Segment {
    pub fn address(&self, x: Vector, reach: f64) -> Option<(usize, Vector)> {
        let [a, b] = self.image;
        let d: Vector = std::array::from_fn(|i| b[i] - a[i]);
        let k = (0..3).max_by(|&i, &j| d[i].abs().total_cmp(&d[j].abs()))?;
        if d[k] == 0. {
            return None;
        }
        let t = ((x[k] - a[k]) / d[k]).clamp(0., 1.);
        let y: Vector = std::array::from_fn(|i| (1. - t) * a[i] + t * b[i]);
        let r: Vector = std::array::from_fn(|i| x[i] - y[i]);
        // Only conversion and affine evaluation roundoff can be masked.
        let same = (0..3).all(|i| {
            // Translating to the span origin and back can leave a
            // residual even for x_i == 0 on the geometric rail.
            let scale = x[i].abs() + a[i].abs() + b[i].abs() + d[i].abs() + self.extent[i];
            r[i].abs() <= 4. * f64::EPSILON * scale
        });
        if !same || dot(r, r) > reach * reach {
            return None;
        }
        let [u, v] = self.ends;
        let at = std::array::from_fn(|i| u[i] + t * (v[i] - u[i]));
        Some((self.parent, at))
    }
}

// A regular neighbour at the same physical station would be able to
// report a one-sided stress. This profile covers exterior rails only.
// The body has already passed the face partition and orientation gates.
pub(super) fn exterior(body: &WideNurbsBody, line: &SimpleRail) -> Result<()> {
    for link in &body.interfaces {
        for side in [&link.first, &link.second] {
            if side.parent_id != line.parent {
                continue;
            }
            let end = if side.upper { int(1) } else { Q::zero() };
            if q(line.ends[0][side.axis]) > end || q(line.ends[1][side.axis]) < end {
                continue;
            }
            let [a, b] = tangent_axes(side.axis);
            if [a, b].into_iter().zip(&side.domain).all(|(k, limits)| {
                q(limits[0]) <= q(line.ends[1][k]) && q(line.ends[0][k]) <= q(limits[1])
            }) {
                return Err("a contact rail meets another analysis parent".into());
            }
        }
    }
    Ok(())
}

#[test]
fn the_two_prisms_integrate_the_reciprocal_distance() {
    // Integral of 1/(u+v) on the unit square. Exercise all orientations
    // and both prism sectors. An omitted or doubled density changes it.
    for along in 0..3 {
        for mask in 0..4 {
            let i = (along + 1) % 3;
            let j = (along + 2) % 3;
            let mut upper = [false; 3];
            upper[i] = mask & 1 != 0;
            upper[j] = mask & 2 != 0;
            let set = ZeroSet::Rail { along, upper };
            for (n, tol) in [(12, 1e-14), (16, 1e-14)] {
                let rule = gauss(n).unwrap();
                let mut value = 0.;
                for sector in 0..set.sectors() {
                    for &(r, wr) in &rule {
                        for &(s, ws) in &rule {
                            let (sign, at) = set.map(sector, r, s, 0.5);
                            assert_eq!(sign, upper);
                            assert_eq!(at[along], 0.5);
                            value += set.weight(wr * ws, r) / (at[i] + at[j]);
                        }
                    }
                }
                assert!((value - 2. * 2.0_f64.ln()).abs() < tol, "{value}");
            }
        }
    }
}
