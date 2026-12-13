//! A meridional strip of a circular pocket, cut parallel to a diameter.
//! Every circular trim is shared by its adjoining planar patches.
use super::*;
use crate::{
    bracket::BracketBlock,
    exact::bezier::{elevate, multiply_linear},
    section_patches::geometry::{affine, segment, H, P},
};

type Curve = Vec<H>;
fn unit(x: i32) -> Q {
    Q::from_integer(x.into())
}
fn rev(a: &Curve) -> Curve {
    a.iter().rev().cloned().collect()
}
fn line(a: &P, b: &P) -> Curve {
    segment(a, b)
}
fn inner_point(c: &P, r: &Q, d: &P) -> P {
    std::array::from_fn(|i| &c[i] + r * &d[i])
}
/// Counterclockwise unit circle up to, but excluding, a half turn. Gauge
/// normalization at both ends makes straight radial joins affine.
// A rational direction is the normalized complex square of (q,p),
// with p/q = sin(theta)/(1+cos(theta)). The real part of B/A
// gives the projective scale which cancels the half-angle denominator.
// Keep its norm near one with small rational factors. Only the speed
// changes, never the circle, trim endpoints or their error certificates.
fn compact_scale(a: &P, b: &P, end: &Q) -> Q {
    let pair = |p: &P| {
        if p[0] == -Q::one() {
            return [Q::zero(), Q::one()];
        }
        let t = &p[1] / (Q::one() + &p[0]);
        [
            Q::from_integer(t.denom().clone()),
            Q::from_integer(t.numer().clone()),
        ]
    };
    let [x, y] = pair(a);
    let [u, v] = pair(b);
    let mut scale = (&x * u + &y * v).abs() / (&x * &x + &y * &y);
    while &scale * &scale * end < Q::one() {
        scale *= unit(2);
    }
    while &scale * &scale * end >= unit(4) {
        scale /= unit(2);
    }
    [
        Q::one(),
        unit(4) / unit(5),
        unit(2) / unit(3),
        unit(1) / unit(2),
    ]
    .map(|k| k * &scale)
    .into_iter()
    .min_by_key(|s| (s * s * end - Q::one()).abs())
    .unwrap()
}

fn arc(a: &P, b: &P, balanced: bool, compact: bool) -> Result<Curve> {
    let cos = &a[0] * &b[0] + &a[1] * &b[1];
    let sin = &a[0] * &b[1] - &a[1] * &b[0];
    if !sin.is_positive() {
        return Err("crossing_sector_orientation");
    }
    let t = sin / (Q::one() + cos);
    let t2 = &t * &t;
    let end = Q::one() + &t2;
    let controls = vec![
        [a[0].clone(), a[1].clone(), Q::one()],
        [&a[0] - &a[1] * &t, &a[1] + &a[0] * &t, Q::one()],
        [&b[0] * &end, &b[1] * &end, end.clone()],
    ];
    // For new off-axis partitions use the symmetric conic gauge whenever
    // the half-angle cosine is rational. Scaling homogeneous control i
    // by lambda^i reparametrizes the same arc. Both endpoint weights
    // then equal one without the large denominator of a cubic product.
    if balanced {
        if let Some(scale) = crate::exact::polynomial::rational_sqrt(&end) {
            return Ok(vec![
                controls[0].clone(),
                controls[1].clone().map(|x| x / &scale),
                [b[0].clone(), b[1].clone(), Q::one()],
            ]);
        }
    }
    if compact {
        let scale = compact_scale(a, b, &end);
        let square = &scale * &scale;
        let adjusted = [
            controls[0].clone(),
            controls[1].clone().map(|x| x * &scale),
            controls[2].clone().map(|x| x * &square),
        ];
        return multiply_linear(&adjusted, &Q::one(), &(Q::one() / (end * square)));
    }
    multiply_linear(&controls, &Q::one(), &(Q::one() / end))
}
fn mid(a: &P, b: &P) -> Result<P> {
    let q = arc(a, b, false, false)?;
    Ok(affine(&crate::exact::bezier::evaluate(
        &q,
        &(Q::one() / unit(2)),
    )))
}
/// Choose a compact rational direction in the open quadrant interval. Arc
/// midpoints obtained by subdividing a parameter already approximated under
/// APPROX can require needlessly large homogeneous coefficients.
fn economical_mid(a: &P, b: &P) -> Result<P> {
    let sign = (&a[0] + &b[0]).signum();
    let parameter = |p: &P| &p[1] / (Q::one() + p[0].abs());
    let mut bounds = [parameter(a), parameter(b)];
    bounds.sort();
    let inset = (&bounds[1] - &bounds[0]) / unit(3);
    let t = crate::exact::simplest_rational_between(&(&bounds[0] + &inset), &(&bounds[1] - &inset))
        .ok_or("crossing_sector_orientation")?;
    let square = &t * &t;
    let den = Q::one() + &square;
    Ok([sign * (Q::one() - square) / &den, unit(2) * t / den])
}

fn physical(curve: &Curve, c: &P, r: &Q) -> Curve {
    curve
        .iter()
        .map(|h| {
            [
                &c[0] * &h[2] + r * &h[0],
                &c[1] * &h[2] + r * &h[1],
                h[2].clone(),
            ]
        })
        .collect()
}
#[derive(Clone)]
pub(super) struct Strip {
    pub arcs: Curve,
    pub outer: Curve,
    pub cut: bool,
}
#[derive(Clone)]
pub(super) struct Core {
    pub degree: [usize; 2],
    pub controls: Curve,
    pub cut: bool,
}
pub(super) struct Plan {
    pub outer: Vec<Strip>,
    pub core: Vec<Core>,
}
/// A Coons chart interpolating four boundary curves with unit end weights.
fn core(edges: [Curve; 4], cut: bool, joins_two_arcs: bool) -> Result<Core> {
    let d = [
        edges[0].len().max(edges[2].len()) - 1,
        edges[1].len().max(edges[3].len()) - 1,
    ];
    let [bottom, right, top, left] = edges;
    let bottom = elevate(&bottom, d[0])?;
    let top = elevate(&rev(&top), d[0])?;
    let left = elevate(&rev(&left), d[1])?;
    let right = elevate(&right, d[1])?;
    let mut controls = vec![];
    for i in 0..=d[0] {
        let u = Q::new(i.into(), d[0].into());
        let a = Q::one() - &u;
        for j in 0..=d[1] {
            let v = Q::new(j.into(), d[1].into());
            let b = Q::one() - &v;
            controls.push(std::array::from_fn(|k| {
                &b * &bottom[i][k] + &v * &top[i][k] + &a * &left[j][k] + &u * &right[j][k]
                    - &b * (&a * &bottom[0][k] + &u * &bottom[d[0]][k])
                    - &v * (&a * &top[0][k] + &u * &top[d[0]][k])
            }));
        }
    }
    // Where two consecutive circular arcs meet smoothly, the map's
    // corner (u=1,v=0) is singular. Every other boundary point must be regular.
    let allowed: &[[bool; 2]] = if joins_two_arcs {
        &[[true, false]]
    } else {
        &[]
    };
    if super::super::jacobian::certify_with_corners(d, &controls, allowed)
        != super::super::jacobian::CertificateStatus::Certified
    {
        return Err("crossing_core_map_uncertified");
    }
    Ok(Core {
        degree: d,
        controls,
        cut,
    })
}
pub(super) fn plan(
    c: &P,
    r: &Q,
    xy: &[[Q; 2]; 2],
    ys: &[Q; 2],
    tip: &Q,
    compact: bool,
) -> Result<Plan> {
    let contacts = super::super::left_circle_contacts(c, r, ys)?;
    let select_mid = if contacts.iter().any(|e| !e.error_mm.is_zero()) {
        economical_mid
    } else {
        mid
    };
    let [lo, hi] = contacts.map(|q| std::array::from_fn::<_, 2, _>(|k| (&q.point[k] - &c[k]) / r));
    if !(lo[1].is_negative() && hi[1].is_positive()) {
        return Err("crossing_chord_must_straddle_axis");
    }
    let mirror = |p: &P| [-p[0].clone(), p[1].clone()];
    let (top, bot) = ([Q::zero(), Q::one()], [Q::zero(), -Q::one()]);
    let (rh, rl) = (mirror(&hi), mirror(&lo));
    // CCW: right cut band, upper cap halves, left cut band, lower cap halves.
    let dirs = [
        rl.clone(),
        rh.clone(),
        select_mid(&rh, &top)?,
        top.clone(),
        select_mid(&top, &hi)?,
        hi.clone(),
        lo.clone(),
        select_mid(&lo, &bot)?,
        bot.clone(),
        select_mid(&bot, &rl)?,
    ];
    let [xl, xh] = xy[0].clone();
    let [yl, yh] = xy[1].clone();
    let outer_pts = [
        [xh.clone(), ys[0].clone()],
        [xh.clone(), ys[1].clone()],
        [xh.clone(), yh.clone()],
        [c[0].clone(), yh.clone()],
        [xl.clone(), yh.clone()],
        [xl.clone(), ys[1].clone()],
        [xl.clone(), ys[0].clone()],
        [xl.clone(), yl.clone()],
        [c[0].clone(), yl.clone()],
        [xh.clone(), yl.clone()],
    ];
    let mut outer = vec![];
    let mut inner = vec![];
    for i in 0..dirs.len() {
        let j = (i + 1) % dirs.len();
        let unit = arc(&dirs[i], &dirs[j], compact || tip != &c[0], compact)?;
        inner.push(physical(&unit, c, r));
        outer.push(Strip {
            arcs: rev(&unit),
            outer: line(&outer_pts[j], &outer_pts[i]),
            cut: i == 5,
        });
    }
    let pts = dirs
        .iter()
        .map(|a| inner_point(c, r, a))
        .collect::<Vec<_>>();
    let midlo = [tip.clone(), ys[0].clone()];
    let midhi = [tip.clone(), ys[1].clone()];
    let mut cells = vec![
        core(
            [
                line(&midlo, &pts[0]),
                inner[0].clone(),
                line(&pts[1], &midhi),
                line(&midhi, &midlo),
            ],
            false,
            false,
        )?,
        core(
            [
                line(&pts[6], &midlo),
                line(&midlo, &midhi),
                line(&midhi, &pts[5]),
                inner[5].clone(),
            ],
            true,
            false,
        )?,
    ];
    for (i, p) in [(1, &midhi), (3, &midhi), (6, &midlo), (8, &midlo)] {
        let j = (i + 2) % dirs.len();
        cells.push(core(
            [
                inner[i].clone(),
                inner[i + 1].clone(),
                line(&pts[j], p),
                line(p, &pts[i]),
            ],
            false,
            true,
        )?);
    }
    Ok(Plan { outer, core: cells })
}
pub(super) fn extrude(id: String, cell: &Core, z: &[Q; 2]) -> Result<BracketBlock> {
    let h = cell
        .controls
        .iter()
        .flat_map(|p| {
            z.iter()
                .map(move |a| [p[0].clone(), p[1].clone(), a * &p[2], p[2].clone()])
        })
        .collect::<Vec<_>>();
    Ok(BracketBlock {
        id,
        degrees: [cell.degree[0], cell.degree[1], 1],
        controls: crate::exact::vector::encode_homogeneous_q(&h)?,
    })
}
/// Ruled annulus. At a fillet, lift the inner edge along the exact meridian;
/// the stock edge rises linearly. Both use the same axial homogeneous gauge.
#[derive(Clone, Copy, PartialEq, Eq)]
pub(super) enum Rim {
    Straight,
    Fillet,
    Chamfer,
}

pub(super) fn ring(
    id: String,
    s: &Strip,
    c: &P,
    r: &Q,
    z: &[Q; 2],
    rim: Rim,
) -> Result<BracketBlock> {
    let degree = s.arcs.len() - 1;
    let out = elevate(&s.outer, degree)?;
    let dz = &z[1] - &z[0];
    let lip = rim == Rim::Fillet;
    let meridian = if lip {
        vec![
            [r.clone(), z[0].clone(), Q::one()],
            [r.clone(), z[1].clone(), Q::one()],
            [(r + &dz) * unit(2), &z[1] * unit(2), unit(2)],
        ]
    } else {
        vec![
            [r.clone(), z[0].clone(), Q::one()],
            [
                if rim == Rim::Chamfer {
                    r + &dz
                } else {
                    r.clone()
                },
                z[1].clone(),
                Q::one(),
            ],
        ]
    };
    let d = if lip { 3 } else { 1 };
    let inn = elevate(&meridian, d)?;
    let outside: Vec<[Q; 2]> = if lip {
        // Multiply the degree-two weight (1,1,2) by the linear outer height.
        let line = vec![[z[0].clone(), Q::one()], [z[1].clone(), Q::one()]];
        let mut h = elevate(&line, 3)?;
        h[2][0] += &z[0] / unit(3);
        h[2][1] += Q::one() / unit(3);
        h[3][0] += &z[1];
        h[3][1] += Q::one();
        h
    } else {
        z.iter().map(|v| [v.clone(), Q::one()]).collect()
    };
    let mut net = vec![];
    for (i, p) in s.arcs.iter().enumerate() {
        for m in &inn {
            net.push([
                &c[0] * &p[2] * &m[2] + &p[0] * &m[0],
                &c[1] * &p[2] * &m[2] + &p[1] * &m[0],
                &p[2] * &m[1],
                &p[2] * &m[2],
            ])
        }
        for m in &outside {
            net.push([
                &out[i][0] * &m[1],
                &out[i][1] * &m[1],
                &out[i][2] * &m[0],
                &out[i][2] * &m[1],
            ])
        }
    }
    let block = BracketBlock {
        id,
        degrees: [degree, 1, d],
        controls: crate::exact::vector::encode_homogeneous_q(&net)?,
    };
    let rails = if lip {
        vec![[None, Some(false), Some(true)]]
    } else {
        vec![]
    };
    if !matches!(
        super::super::jacobian3::verdict(block.degrees, &block.controls, &rails),
        super::super::jacobian3::Verdict::Certified
    ) {
        return Err("crossing_annulus_jacobian_uncertified");
    }
    Ok(block)
}
#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn intersected_curved_strip_preserves_a_rational_fillet() {
        let q = |a: i64, b: i64| Q::new(a.into(), b.into());
        let c = [unit(4), unit(4)];
        let xy = [[q(0, 1), q(8, 1)], [q(0, 1), q(8, 1)]];
        let p = plan(&c, &Q::one(), &xy, &[q(17, 5), q(23, 5)], &c[0], false).unwrap();
        let levels = [q(0, 1), q(7, 2), q(15, 4), q(17, 4), q(83, 16), q(21, 4)];
        let mut blocks = vec![];
        for (j, pair) in levels.windows(2).enumerate() {
            let z = [pair[0].clone(), pair[1].clone()];
            for (k, s) in p.outer.iter().enumerate() {
                if s.cut && (j == 1 || j == 2) {
                    continue;
                }
                blocks.push(
                    ring(
                        format!("corona-{k}-{j}"),
                        s,
                        &c,
                        &Q::one(),
                        &z,
                        if j == 4 { Rim::Fillet } else { Rim::Straight },
                    )
                    .unwrap(),
                );
            }
            if j < 2 {
                for (k, b) in p.core.iter().enumerate() {
                    if b.cut && j == 1 {
                        continue;
                    }
                    blocks.push(extrude(format!("fill-{k}-{j}"), b, &z).unwrap());
                }
            }
        }
        let topology = crate::incidence::enumerate_faces(&blocks).unwrap();
        assert!(topology.collapsed.is_empty());
        let parents = blocks
            .iter()
            .map(|b| NurbsVolume::from_bezier(b).unwrap())
            .collect();
        use crate::{
            constraint_system::Ratio,
            incidence::BlockSide,
            nurbs_interface::{BoundaryRegion, VolumeInterface},
        };
        let region = |s: &BlockSide| BoundaryRegion {
            parent_id: s.block.clone(),
            axis: s.axis,
            upper: s.upper,
            domain: [[Ratio::zero(), Ratio::one()]; 2],
        };
        let body = NurbsBody {
            parents,
            interfaces: topology
                .interfaces
                .iter()
                .map(|l| VolumeInterface {
                    first: region(&l.first),
                    second: region(&l.second),
                    orientation: l.orientation,
                })
                .collect(),
            embedded_edges: vec![],
            boundary_regions: topology
                .exterior
                .iter()
                .map(|s| DesignBoundaryRegion {
                    feature: "surface".into(),
                    lineage: object([("role", Json::String("boundary".into()))]),
                    metadata: object([]),
                    region: region(s),
                })
                .collect(),
        };
        body.validate_structure().unwrap();
        body.validate_interface_orientation().unwrap();
        if let Ok(name) = std::env::var("SOLIDCRAFT_CROSSING_WITNESS") {
            std::fs::write(format!("{name}.json"), body.to_json().to_string()).unwrap();
            std::fs::write(
                format!("{name}.step"),
                body.export_step_split_edges().unwrap(),
            )
            .unwrap();
        }
    }
}
