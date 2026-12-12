//! Exact local map classification for native geometry and derived views.
//!
//! On a proof leaf meeting a single rail, s+t (inward normalized distances)
//! has zero Bernstein coefficients precisely on that rail and positive
//! coefficients everywhere else. The same coefficient pattern for N gives
//! m(s+t) <= N <= M(s+t) by taking extrema of the finite nonzero ratios.
//! Rescaling leaf coordinates and dividing by the bounded positive W^4
//! preserves the comparison with strictly positive constants. Hence both
//! inward derivatives are positive on the rail, where the map has rank two.
//! Bounded parametric Q2 gradients and cofactors give stiffness density
//! O(1/(s+t)), integrable across the two transverse coordinates.
use crate::{constraint_system::Ratio, nurbs_volume::BezierCellView};
type Result<T> = std::result::Result<T, &'static str>;
use crate::exact::{
    tensor_jacobian::homogeneous_jacobian_coefficients, tensor_subdivision::split_axis_half,
};
use num_rational::BigRational;
use num_traits::{Signed, Zero};

pub type Rail = [(usize, bool); 2];
const PROOF_SPLITS: usize = 6;

fn indices(degrees: [usize; 3], n: usize) -> [usize; 3] {
    [
        n / ((1 + degrees[1]) * (1 + degrees[2])),
        (n / (1 + degrees[2])) % (1 + degrees[1]),
        n % (1 + degrees[2]),
    ]
}

fn on_rail(at: [usize; 3], degrees: [usize; 3], rail: &Rail) -> bool {
    rail.iter()
        .all(|&(axis, upper)| at[axis] == if upper { degrees[axis] } else { 0 })
}

fn detect(degrees: [usize; 3], values: &[BigRational]) -> Vec<Rail> {
    let mut rails = Vec::new();
    for a in 0..3 {
        for b in a + 1..3 {
            for s in [false, true] {
                for t in [false, true] {
                    let rail = [(a, s), (b, t)];
                    if values
                        .iter()
                        .enumerate()
                        .all(|(i, v)| v.is_zero() || !on_rail(indices(degrees, i), degrees, &rail))
                    {
                        rails.push(rail);
                    }
                }
            }
        }
    }
    rails
}

/// All homogeneous controls along the edge project to a single point.
/// Products of two signed 64-bit components fit in signed 128 bits.
fn collapsed(d: [usize; 3], h: &[[i64; 4]], rail: &Rail) -> bool {
    let mut edge = h
        .iter()
        .enumerate()
        .filter(|(i, _)| on_rail(indices(d, *i), d, rail))
        .map(|(_, x)| x);
    let Some(a) = edge.next() else { return false };
    edge.all(|b| {
        (0..3).all(|c| i128::from(a[c]) * i128::from(b[3]) == i128::from(b[c]) * i128::from(a[3]))
    })
}

// The coefficient support of (s+t)^2 starts at total transverse
// index two. Positive ratios give both bounds on the whole cell.
fn quadratic(d: [usize; 3], values: &[BigRational], rail: &Rail) -> bool {
    rail.iter().all(|&(axis, _)| d[axis] >= 2)
        && values.iter().enumerate().all(|(i, value)| {
            let at = indices(d, i);
            let order: usize = rail
                .iter()
                .map(|&(a, high)| if high { d[a] - at[a] } else { at[a] })
                .sum();
            if order < 2 {
                value.is_zero()
            } else {
                value.is_positive()
            }
        })
}

fn prove(
    degrees: [usize; 3],
    coefficients: &[BigRational],
    rails: &[Rail],
    depth: usize,
) -> Result<()> {
    // When multiple parallel rails meet a single cell, first isolate their
    // neighborhoods. A crossing or collapsed face is outside this class.
    let isolated = rails.len() <= 1;
    if isolated
        && coefficients.iter().enumerate().all(|(i, v)| {
            if rails
                .first()
                .is_some_and(|r| on_rail(indices(degrees, i), degrees, r))
            {
                v.is_zero()
            } else {
                v.is_positive()
            }
        })
    {
        return Ok(());
    }
    if depth == PROOF_SPLITS {
        return Err("unproved simple-rail or regular native Jacobian");
    }
    let axis = depth % 3;
    let (left, right) = split_axis_half(degrees, coefficients, axis)?;
    for (upper, child) in [(false, left), (true, right)] {
        let local: Vec<_> = rails
            .iter()
            .copied()
            .filter(|r| !r.contains(&(axis, !upper)))
            .collect();
        prove(degrees, &child, &local, depth + 1)?;
    }
    Ok(())
}

#[cfg(test)]
fn classify(degrees: [usize; 3], controls: &[[i64; 4]]) -> Result<Vec<Rail>> {
    Ok(analyze(degrees, controls)?.parts().0.to_vec())
}

fn analyze(degrees: [usize; 3], controls: &[[i64; 4]]) -> Result<MapClass> {
    if controls.iter().any(|h| h[3] <= 0) {
        return Err("nonpositive native geometry weight");
    }
    let original = degrees;
    let (degrees, coefficients) = homogeneous_jacobian_coefficients(degrees, controls)?;
    let rails = detect(degrees, &coefficients);
    if let [rail] = rails.as_slice() {
        if collapsed(original, controls, rail) && quadratic(degrees, &coefficients, rail) {
            return Ok(MapClass::QuadraticPole(*rail));
        }
    }
    // A single zero corner coefficient and all other coefficients
    // positive give det J comparable to s+t+r in inward coordinates.
    if rails.is_empty() && !degrees.contains(&0) {
        if let Some(i) = coefficients.iter().position(Zero::is_zero) {
            let at = indices(degrees, i);
            if (0..3).all(|a| at[a] == 0 || at[a] == degrees[a])
                && coefficients
                    .iter()
                    .enumerate()
                    .all(|(j, x)| j == i || x.is_positive())
            {
                return Ok(MapClass::SimpleVertex(at.map(|x| x != 0)));
            }
        }
    }
    let parallel = rails
        .windows(2)
        .all(|r| r[0].map(|a| a.0) == r[1].map(|a| a.0));
    if !parallel || prove(degrees, &coefficients, &rails, 0).is_err() {
        if rails.iter().any(|r| collapsed(original, controls, r)) {
            return Err("unproved collapsed trace");
        }
        let corners = sector_plan(degrees, &coefficients)?;
        return Ok(MapClass::Sectors { rails, corners });
    }
    if rails.is_empty() {
        return Ok(MapClass::Regular);
    }
    if rails.iter().any(|r| collapsed(original, controls, r)) {
        if rails.len() != 1 {
            return Err("multiple rails including a collapsed trace");
        }
        return Ok(MapClass::SimplePole(rails[0]));
    }
    Ok(MapClass::SimpleEdges(rails))
}

#[cfg(test)]
mod tests {
    use super::*;
    // X=(u,2uv+v^2,w) has det DX=2(u+v). The oracle tracks cyclic
    // permutations of the reference axes and independent chart reflections.
    #[test]
    fn generated_simple_rail_maps_in_all_chart_orientations() {
        let mut state = 0x5ca1e_u32;
        for seed in 0..50 {
            state = state.wrapping_mul(1664525).wrapping_add(1013904223);
            let scale = 1 + i64::from(state % 13);
            let shift = seed % 3;
            let upper = [seed % 2 != 0, seed % 4 >= 2, seed % 8 >= 4];
            let d = std::array::from_fn(|a| [1, 2, 1][(a + shift) % 3]);
            let mut net = Vec::new();
            for n in 0..12 {
                let idx = indices(d, n);
                let mut src = [0; 3];
                for a in 0..3 {
                    src[(a + shift) % 3] = if upper[a] { d[a] - idx[a] } else { idx[a] } as i64;
                }
                let [i, j, k] = src;
                let x = [i, i * j + i64::from(j == 2), k];
                let p: [i64; 3] = std::array::from_fn(|a| {
                    let sign = if upper[a] { -1 } else { 1 };
                    i64::from(state % 41) + a as i64 + sign * scale * x[(a + shift) % 3]
                });
                net.push([p[0], p[1], p[2], 1]);
            }
            let rail: Vec<_> = (0..3)
                .filter(|a| (a + shift) % 3 != 2)
                .map(|a| (a, upper[a]))
                .collect();
            assert_eq!(classify(d, &net).unwrap(), vec![[rail[0], rail[1]]]);
        }
    }

    #[test]
    fn generated_collapsed_quadratic_poles() {
        let mut state = 0x5ca1e_u32;
        for seed in 0..50 {
            state = state.wrapping_mul(1664525).wrapping_add(1013904223);
            let scale = 1 + i64::from(state % 13);
            let shift = seed % 3;
            let upper = [seed % 2 != 0, seed % 4 >= 2, seed % 8 >= 4];
            let d = std::array::from_fn(|a| [1, 2, 1][(a + shift) % 3]);
            let mut net = Vec::new();
            for n in 0..12 {
                let idx = indices(d, n);
                let mut src = [0; 3];
                for a in 0..3 {
                    src[(a + shift) % 3] = if upper[a] { d[a] - idx[a] } else { idx[a] } as i64;
                }
                let [i, j, k] = src;
                // X=(2s,2t(s+t),2u(s+t)), determinant 8(s+t)(s+2t).
                let x = [2 * i, i * j + 2 * i64::from(j == 2), k * (2 * i + j)];
                let p: [i64; 3] = std::array::from_fn(|a| {
                    let sign = if upper[a] { -1 } else { 1 };
                    i64::from(state % 41) + a as i64 + sign * scale * x[(a + shift) % 3]
                });
                net.push([p[0], p[1], p[2], 1]);
            }
            let rail: Vec<_> = (0..3)
                .filter(|a| (a + shift) % 3 != 2)
                .map(|a| (a, upper[a]))
                .collect();
            assert!(collapsed(d, &net, &[rail[0], rail[1]]));
            assert_eq!(classify(d, &net).unwrap(), vec![[rail[0], rail[1]]]);
        }
    }

    #[test]
    fn generated_simple_vertices() {
        let mut state = 0x5ca1e_u32;
        for seed in 0..50 {
            state = state.wrapping_mul(1664525).wrapping_add(1013904223);
            let scale = 1 + i64::from(state % 13);
            let shift = seed % 3;
            let upper = [seed % 2 != 0, seed % 4 >= 2, seed % 8 >= 4];
            let d = std::array::from_fn(|a| [1, 2, 1][(a + shift) % 3]);
            let mut net = Vec::new();
            for n in 0..12 {
                let idx = indices(d, n);
                let mut src = [0; 3];
                for a in 0..3 {
                    src[(a + shift) % 3] = if upper[a] { d[a] - idx[a] } else { idx[a] } as i64;
                }
                let [i, j, k] = src;
                // X=(s,t(s+u+t),u) has a single simple vertex.
                let x = [2 * i, j * (i + k) + 2 * i64::from(j == 2), 2 * k];
                let p: [i64; 3] = std::array::from_fn(|a| {
                    let sign = if upper[a] { -1 } else { 1 };
                    i64::from(state % 41) + a as i64 + sign * scale * x[(a + shift) % 3]
                });
                net.push([p[0], p[1], p[2], 1]);
            }
            assert_eq!(analyze(d, &net).unwrap(), MapClass::SimpleVertex(upper));
        }
    }

    #[test]
    fn quadratic_without_collapse_is_not_a_pole() {
        // X=(s,t(s²+st+t²/3),u), det=(s+t)². The trace is a line.
        let d = [2, 3, 1];
        let h = (0..24)
            .map(|n| {
                let [i, j, k] = indices(d, n);
                [
                    3 * i as i64,
                    (2 * j * usize::from(i == 2)
                        + i * j * (j.saturating_sub(1)) / 2
                        + 2 * usize::from(j == 3)) as i64,
                    6 * k as i64,
                    6,
                ]
            })
            .collect::<Vec<_>>();
        assert!(!collapsed(d, &h, &[(0, false), (1, false)]));
        assert!(classify(d, &h).is_err());
    }
    #[test]
    fn refuses_accidental_zeros_and_higher_order_singularities() {
        let d = [2, 2, 1];
        // Scalar numerators with a double zero, an isolated vertex or a
        // negative subregion. All have finite values at interior Gauss nodes.
        for f in [0, 1, 2] {
            let net = (0..18)
                .map(|n| {
                    let [i, j, k] = indices(d, n);
                    let value = match f {
                        0 => 2 * i64::from(i == 2) + 2 * i64::from(j == 2) + i as i64 * j as i64,
                        1 => (i + j + k) as i64,
                        _ => (i + j) as i64 - 1,
                    };
                    BigRational::from_integer(value.into())
                })
                .collect::<Vec<_>>();
            assert!(prove(d, &net, &detect(d, &net), 0).is_err());
        }
    }
}

/// Local determinant bounds in inward coordinates on a certified span.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum MapClass {
    Regular,
    SimpleEdges(Vec<Rail>),
    SimpleVertex([bool; 3]),
    SimplePole(Rail),
    QuadraticPole(Rail),
    Sectors {
        rails: Vec<Rail>,
        corners: Vec<SectorCorner>,
    },
}
impl MapClass {
    pub(crate) fn parts(&self) -> (&[Rail], Option<[bool; 3]>, Option<Rail>) {
        match self {
            Self::Regular => (&[], None, None),
            Self::SimpleEdges(e) | Self::Sectors { rails: e, .. } => (e, None, None),
            Self::SimpleVertex(v) => (&[], Some(*v), None),
            Self::SimplePole(e) | Self::QuadraticPole(e) => {
                (std::slice::from_ref(e), None, Some(*e))
            }
        }
    }
}
/// Exact temporary restriction. Singular locations refer to the source
/// span; descendants inherit only incident loci.
pub struct CertifiedSpan {
    pub source: BezierCellView,
    pub bounds: [[Ratio; 2]; 3],
    pub class: MapClass,
}
impl BezierCellView {
    /// Classify directly from constructor output without a mechanical job.
    pub fn map_class(&self) -> Result<MapClass> {
        let b = &self.block;
        analyze(b.degrees, &b.controls)
    }
}
impl super::NurbsBody {
    /// Geometry-only certificate plan, independent of material, load and basis.
    pub fn certified_spans(&self, budget: usize) -> Result<Vec<CertifiedSpan>> {
        self.validate_interface_orientation()?;
        self.analysis_spans(budget)
            .map_err(|_| "native conforming span extraction failed or exceeded cell budget")?
            .into_iter()
            .map(|(source, bounds)| {
                let class = source.map_class()?;
                Ok(CertifiedSpan {
                    source,
                    bounds,
                    class,
                })
            })
            .collect()
    }
}

/// A corner of the integration cube and the positive integer powers used
/// on inward distances. Other corners have a strictly positive constant.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct SectorCorner {
    pub upper: [bool; 3],
    pub powers: [usize; 3],
}
pub(crate) const ORDERS: [[usize; 3]; 6] = [
    [0, 1, 2],
    [0, 2, 1],
    [1, 0, 2],
    [1, 2, 0],
    [2, 0, 1],
    [2, 1, 0],
];

/// In each half cube, every positive Bernstein term bounds the determinant
/// below by a positive multiple of its inward monomial. Under x_i=y_i^p_i,
/// y_order=(r,rs,rst), the Jacobian exponent for each variable is its
/// suffix sum of powers minus one. A witness per ordering therefore bounds
/// the pulled-back reciprocal determinant including the volume measure.
fn sector_plan(d: [usize; 3], c: &[BigRational]) -> Result<Vec<SectorCorner>> {
    if c.iter().any(Signed::is_negative) {
        return Err("sector proof requires nonnegative coefficients");
    }
    let mut out = vec![];
    for mask in 0..8 {
        let upper = [0, 1, 2].map(|a| mask & (1 << a) != 0);
        let mut terms = Vec::new();
        for (i, _) in c.iter().enumerate().filter(|(_, v)| v.is_positive()) {
            let at = indices(d, i);
            let exp = [0, 1, 2].map(|a| if upper[a] { d[a] - at[a] } else { at[a] });
            if exp.iter().sum::<usize>() < 6 {
                terms.push(exp);
            }
        }
        if terms.contains(&[0; 3]) {
            continue;
        }
        let powers = (0usize..8)
            .map(|bits| [0, 1, 2].map(|a| 1 + ((bits >> a) & 1usize)))
            .find(|p| {
                ORDERS.iter().all(|order| {
                    terms.iter().any(|e| {
                        let (mut need, mut have) = (0, 0);
                        order.iter().rev().all(|&a| {
                            need += p[a] * e[a];
                            have += p[a];
                            need < have
                        })
                    })
                })
            })
            .ok_or("unproved integrability in a native corner sector")?;
        out.push(SectorCorner { upper, powers });
    }
    Ok(out)
}

#[test]
fn generated_junctions_have_integrable_sector_witnesses() {
    // X=(s,t,w*(s*t+w/2)), det=s*t+w. The zero rails intersect
    // but neither is collapsed. Transform the physical and chart axes.
    let mut state = 0x94ab67_u32;
    for seed in 0..50 {
        state = state.wrapping_mul(1664525).wrapping_add(1013904223);
        let shift = seed % 3;
        let scale = 1 + i64::from(state % 17);
        let d = [0, 1, 2].map(|a| [1, 1, 2][(a + shift) % 3]);
        let net = (0..12)
            .map(|n| {
                let at = indices(d, n);
                let mut u = [0i64; 3];
                for a in 0..3 {
                    u[(a + shift) % 3] = if (seed >> a) & 1 == 1 {
                        d[a] - at[a]
                    } else {
                        at[a]
                    } as i64;
                }
                let [s, t, w] = u;
                let xyz = [0, 1, 2].map(|a| {
                    let sign = if (seed >> a) & 1 == 1 { -1 } else { 1 };
                    scale * sign * [2 * s, 2 * t, w * s * t + i64::from(w == 2)][(a + shift) % 3]
                        + i64::from(state % 37)
                });
                [xyz[0], xyz[1], xyz[2], 2]
            })
            .collect::<Vec<_>>();
        let MapClass::Sectors { rails, corners } = analyze(d, &net).unwrap() else {
            panic!("missing sectors")
        };
        assert_eq!((rails.len(), corners.len()), (2, 3));
    }
}
