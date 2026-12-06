//! Assemble disjoint cap treatments as spans of the existing layer parent.

use super::caps::{sizes, CapTreatment};
use super::coons::CoonsPatch;
use super::geometry::H;
use crate::edge_ops::EdgeOperation;
use crate::exact::bezier::{elevate, Q};
use crate::nurbs_volume::NurbsVolume;
use num_traits::{One, Zero};

type Result<T> = std::result::Result<T, &'static str>;
type Treatment<'a> = (&'a CoonsPatch, &'a CapTreatment);
type Elevate = dyn Fn([usize; 2], &[H], [usize; 2]) -> Result<Vec<H>>;
type Knots = dyn Fn(&[Q], usize) -> Result<Vec<crate::constraint_system::Ratio>>;

/// A cap interval is measured in physical height, independently of the
/// pre-existing layer containing it.
pub(super) fn interval(z: &[Q; 2], cap: &CapTreatment) -> Result<[Q; 2]> {
    let b = sizes(cap.operation)?[1].clone();
    if &z[1] - &z[0] < b {
        return Err("cap_treatment_crosses_layer");
    }
    Ok(if cap.upper {
        [&z[1] - b, z[1].clone()]
    } else {
        [z[0].clone(), &z[0] + b]
    })
}

/// One span of a parent in height: homogeneous weight `q` and height
/// numerator `h` (shared by every treatment acting there: the height law),
/// and the displacement numerator of each treatment (zero where inactive),
/// all Bernstein of the same degree.
struct Span {
    range: [Q; 2],
    q: Vec<Q>,
    h: Vec<Q>,
    p: Vec<Vec<Q>>,
}

/// Treatments of one cap side share a height law: the fillet's rational law
/// where a fillet acts (all fillets of a side have the same size), linear
/// elsewhere. A chamfer is linear in height, so in the fillet's law its
/// displacement numerator is `a (h - z_s q) / b` (`z_s` its start height):
/// exact. A chamfer shorter than a fillet of the same side would need a
/// knot at an irrational parameter of the fillet's law; refused.
fn side_spans(
    z: &[Q; 2],
    treatments: &[Treatment<'_>],
    upper: bool,
    degree: usize,
) -> Result<Vec<Span>> {
    let side: Vec<usize> = (0..treatments.len())
        .filter(|&i| treatments[i].1.upper == upper)
        .collect();
    if side.is_empty() {
        return Ok(Vec::new());
    }
    let fillet = |i: &usize| matches!(treatments[*i].1.operation, EdgeOperation::Fillet { .. });
    let fillets: Vec<[Q; 2]> = side
        .iter()
        .filter(|i| fillet(i))
        .map(|&i| sizes(treatments[i].1.operation))
        .collect::<Result<_>>()?;
    if fillets.windows(2).any(|w| w[0] != w[1]) {
        return Err("cap_treatment_unequal_fillets_on_one_cap");
    }
    let fillet_height = fillets.first().map(|s| s[1].clone());
    let mut heights = Vec::new();
    for &i in &side {
        let b = sizes(treatments[i].1.operation)?[1].clone();
        if fillet_height.as_ref().is_some_and(|f| &b < f) {
            return Err("cap_treatment_chamfer_shorter_than_fillet_on_one_cap");
        }
        interval(z, treatments[i].1)?;
        heights.push(b);
    }
    heights.sort();
    heights.dedup();
    // Breaks measured from the cap: 0 < b_1 < ... < b_n.
    let mut from_cap = vec![Q::zero()];
    from_cap.extend(heights);
    let at = |d: &Q| if upper { &z[1] - d } else { &z[0] + d };
    let mut out = Vec::new();
    for w in from_cap.windows(2) {
        let range = if upper {
            [at(&w[1]), at(&w[0])]
        } else {
            [at(&w[0]), at(&w[1])]
        };
        let curved = w[0].is_zero() && fillet_height.is_some();
        let cap = if upper { &z[1] } else { &z[0] };
        out.push(span(range, cap, treatments, &side, upper, curved, degree)?);
    }
    if upper {
        out.reverse();
    }
    Ok(out)
}

/// One span of a cap side; `cap` is the cap height.
fn span(
    range: [Q; 2],
    cap: &Q,
    treatments: &[Treatment<'_>],
    side: &[usize],
    upper: bool,
    curved: bool,
    degree: usize,
) -> Result<Span> {
    let one = Q::one();
    let two = Q::from_integer(2.into());
    let [z0, z1] = range.clone();
    // Height law (q, h): z = h / q.
    let (q, h) = match (curved, upper) {
        (true, true) => (
            vec![one.clone(), one.clone(), two.clone()],
            vec![z0.clone(), z1.clone(), &two * &z1],
        ),
        (true, false) => (
            vec![two.clone(), one.clone(), one.clone()],
            vec![&two * &z0, z0.clone(), z1.clone()],
        ),
        (false, _) => (vec![one.clone(), one], vec![z0, z1]),
    };
    let mut p = Vec::with_capacity(treatments.len());
    for (i, (_, treatment)) in treatments.iter().enumerate() {
        let [a, b] = sizes(treatment.operation)?;
        // Active when the span lies within the treatment's own interval.
        let active = side.contains(&i)
            && if upper {
                range[0] >= cap - &b
            } else {
                range[1] <= cap + &b
            };
        let row = match (active, treatment.operation) {
            (false, _) => vec![Q::zero(); q.len()],
            (true, EdgeOperation::Fillet { .. }) => {
                if !curved {
                    return Err("cap_treatment_fillet_outside_its_law");
                }
                if upper {
                    vec![Q::zero(), Q::zero(), &two * &a]
                } else {
                    vec![&two * &a, Q::zero(), Q::zero()]
                }
            }
            // delta = a (z - (cap - b)) / b above, a ((cap + b) - z) / b
            // below; with z = h / q the numerator is linear in (h, q).
            (true, EdgeOperation::Chamfer { .. }) => {
                let k = &a / &b;
                h.iter()
                    .zip(&q)
                    .map(|(hi, qi)| {
                        if upper {
                            &k * (hi - qi * (cap - &b))
                        } else {
                            &k * (qi * (cap + &b) - hi)
                        }
                    })
                    .collect()
            }
        };
        p.push(row);
    }
    let elevate1 = |c: &[Q]| -> Result<Vec<Q>> {
        let rows: Vec<[Q; 1]> = c.iter().map(|v| [v.clone()]).collect();
        Ok(elevate(&rows, degree)?.into_iter().map(|[v]| v).collect())
    };
    Ok(Span {
        range,
        q: elevate1(&q)?,
        h: elevate1(&h)?,
        p: p.iter().map(|r| elevate1(r)).collect::<Result<_>>()?,
    })
}

/// Ordered spans of a parent: lower cap side, the original extrusion where
/// nonempty, upper cap side.
fn spans(z: &[Q; 2], treatments: &[Treatment<'_>], degree: usize) -> Result<Vec<Span>> {
    let lower = side_spans(z, treatments, false, degree)?;
    let upper = side_spans(z, treatments, true, degree)?;
    let start = lower.last().map_or(z[0].clone(), |s| s.range[1].clone());
    let end = upper.first().map_or(z[1].clone(), |s| s.range[0].clone());
    if end < start {
        return Err("cap_treatment_layers_overlap");
    }
    let mut out = lower;
    if start < end {
        out.push(span(
            [start, end],
            &z[0],
            treatments,
            &[],
            false,
            false,
            degree,
        )?);
    }
    out.extend(upper);
    Ok(out)
}

/// Common planar basis for the original map and each cap's displacement.
fn grids(
    base: &CoonsPatch,
    treatments: &[Treatment<'_>],
    target: [usize; 2],
    elevate: &Elevate,
) -> Result<Vec<(H, Vec<H>)>> {
    let [pu, pv] = target;
    let (nu, nv) = (base.u_breaks.len() - 1, base.v_breaks.len() - 1);
    let sv = pv * nv + 1;
    let mut grid = vec![None; (pu * nu + 1) * sv];
    for (c, (degree, net)) in base.nets.iter().enumerate() {
        let e0 = elevate(*degree, net, target)?;
        let moved = treatments
            .iter()
            .map(|(patch, cap)| {
                let (d, n) = &patch.nets[c];
                Ok((elevate(*d, n, target)?, sizes(cap.operation)?[0].clone()))
            })
            .collect::<Result<Vec<_>>>()?;
        for i in 0..=pu {
            for j in 0..=pv {
                let k = i * (pv + 1) + j;
                let mut directions = Vec::new();
                for (e1, a) in &moved {
                    if e0[k][2] != e1[k][2] {
                        return Err("cap_treatment_weights_changed");
                    }
                    directions.push([
                        (&e1[k][0] - &e0[k][0]) / a,
                        (&e1[k][1] - &e0[k][1]) / a,
                        Q::zero(),
                    ]);
                }
                let value = (e0[k].clone(), directions);
                let slot = &mut grid[((c / nv) * pu + i) * sv + (c % nv) * pv + j];
                if slot.as_ref().is_some_and(|old| old != &value) {
                    return Err("section_patches_cells_not_conforming");
                }
                *slot = Some(value);
            }
        }
    }
    grid.into_iter()
        .map(|v| v.ok_or("section_patches_incomplete_net"))
        .collect()
}

/// One parent, including the cap treatments of both sides when their
/// physical supports are disjoint. The unchanged span has the original
/// linear height map.
pub(crate) fn parent(
    id: String,
    base: &CoonsPatch,
    treatments: &[Treatment<'_>],
    z: &[Q; 2],
    at_least: [usize; 2],
    elevate: &Elevate,
    knots: &Knots,
) -> Result<NurbsVolume> {
    for (moved, _) in treatments {
        if base.nets.len() != moved.nets.len()
            || base.u_breaks != moved.u_breaks
            || base.v_breaks != moved.v_breaks
        {
            return Err("cap_treatment_layout_changed");
        }
    }
    for upper in [false, true] {
        let side: Vec<&CoonsPatch> = treatments
            .iter()
            .filter(|(_, c)| c.upper == upper)
            .map(|(p, _)| *p)
            .collect();
        certify_sections(base, &side, elevate)?;
    }
    let degree_of = |k: usize| {
        std::iter::once(base)
            .chain(treatments.iter().map(|(p, _)| *p))
            .flat_map(|p| &p.nets)
            .map(|(d, _)| d[k])
            .max()
            .unwrap_or(1)
            .max(at_least[k])
    };
    let (pu, pv) = (degree_of(0), degree_of(1));
    let grid = grids(base, treatments, [pu, pv], elevate)?;
    let pw = if treatments
        .iter()
        .any(|(_, c)| matches!(c.operation, EdgeOperation::Fillet { .. }))
    {
        2
    } else {
        1
    };
    let spans = spans(z, treatments, pw)?;
    let nw = pw * spans.len() + 1;
    let mut controls = Vec::with_capacity(grid.len() * nw);
    for (h, directions) in &grid {
        for (n, span) in spans.iter().enumerate() {
            for k in usize::from(n > 0)..=pw {
                let (q, height) = (&span.q[k], &span.h[k]);
                let (mut x, mut y) = (&h[0] * q, &h[1] * q);
                for (d, p) in directions.iter().zip(&span.p) {
                    x += &p[k] * &d[0];
                    y += &p[k] * &d[1];
                }
                controls.push([x, y, height * &h[2], &h[2] * q]);
            }
        }
    }
    let mut breaks = vec![Q::zero()];
    for span in &spans {
        breaks.push((&span.range[1] - &z[0]) / (&z[1] - &z[0]));
    }
    let volume = NurbsVolume {
        id,
        degrees: [pu, pv, pw],
        knots: [
            knots(&base.u_breaks, pu)?,
            knots(&base.v_breaks, pv)?,
            knots(&breaks, pw)?,
        ],
        shape: [
            pu * (base.u_breaks.len() - 1) + 1,
            pv * (base.v_breaks.len() - 1) + 1,
            nw,
        ],
        controls: crate::curved_skeleton::integral_controls(&controls)
            .map_err(|_| "cap_treatment_offset_exceeds_native_integers")?,
    };
    volume
        .validate()
        .map_err(|_| "section_patches_invalid_parent")?;
    Ok(volume)
}

/// Certify every intermediate planar section of one cap side: the section
/// at a height is the base plus each treatment's full offset scaled by its
/// own fraction in `[0, 1]`; every combination of fractions is certified
/// (box family). Height is monotone in each span; only the declared cap
/// boundary singularity of a fillet is allowed.
fn certify_sections(base: &CoonsPatch, moved: &[&CoonsPatch], elevate: &Elevate) -> Result<()> {
    if moved.is_empty() {
        return Ok(());
    }
    for (c, (d0, n0)) in base.nets.iter().enumerate() {
        let target = moved.iter().fold([d0[0], d0[1]], |t, m| {
            let d = m.nets[c].0;
            [t[0].max(d[0]), t[1].max(d[1])]
        });
        let e0 = elevate(*d0, n0, target)?;
        let shifts = moved
            .iter()
            .map(|m| {
                let (d1, n1) = &m.nets[c];
                let e1 = elevate(*d1, n1, target)?;
                Ok(e0
                    .iter()
                    .zip(&e1)
                    .map(|(a, b)| [&b[0] - &a[0], &b[1] - &a[1], &b[2] - &a[2]])
                    .collect::<Vec<H>>())
            })
            .collect::<Result<Vec<_>>>()?;
        // A treatment that does not move this cell adds no parameter.
        let moving: Vec<&[H]> = shifts
            .iter()
            .filter(|s| s.iter().any(|h| h.iter().any(|v| !v.is_zero())))
            .map(|s| s.as_slice())
            .collect();
        let corners = [
            None,
            Some([false, false]),
            Some([false, true]),
            Some([true, false]),
            Some([true, true]),
        ];
        if !corners
            .iter()
            .any(|&c| super::jacobian::certify_families(target, &e0, &moving, c))
        {
            return Err("cap_treatment_uncertified_cell");
        }
    }
    Ok(())
}
