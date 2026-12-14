//! Collar construction for curved loops on top of the polygon planner.
//!
//! The polygon planner partitions the material bounded by exact polygons:
//! exact loops as given, and, for every curved loop, an offset polygon on its
//! material side (integer grid). The thin band between each curved loop and
//! its offset polygon is built here as a collar of tensor blocks: one curved
//! side (the exact restriction of a source span), one straight side on the
//! offset polygon and two straight radial sides. Planner vertices that fall on
//! an offset-polygon edge become radial splits of the collar, so every shared
//! trace has one canonical representation on both sides.

use super::input::{Sketch, Span};
use crate::bracket::BracketBlock;
use crate::exact::bezier::{elevate, evaluate, restrict, Q};
use crate::incidence::BlockSide;
use crate::sketch_layers::{PlannerStrategy, SketchLayers, SketchLineageInput, SketchLoop};
use num_bigint::BigInt;
use num_integer::Integer;
use num_traits::{One, Signed, ToPrimitive, Zero};
use std::collections::{BTreeMap, BTreeSet};

const PLANNER_RANGE: i64 = 4096;
const MAX_SCALE_DOUBLINGS: u32 = 24;
const MIN_DYADIC_BITS: u32 = 8;
const MAX_DYADIC_BITS: u32 = 40;

pub(crate) type SpanKey = (usize, usize);

pub(crate) fn loops(sketch: &Sketch) -> Vec<&[Span]> {
    std::iter::once(&sketch.outer.spans[..])
        .chain(sketch.operations.iter().map(|o| &o.contour.spans[..]))
        .collect()
}

pub(crate) fn is_curved(spans: &[Span]) -> bool {
    spans.iter().any(|s| !s.exact_line)
}

pub(crate) fn internal_loop(l: usize) -> String {
    format!("loop{l}")
}

pub(crate) fn internal_entity(l: usize, s: usize) -> String {
    format!("s{l}_{s}")
}

fn q_int(v: i64) -> Q {
    Q::from_integer(BigInt::from(v))
}

pub(crate) fn euclid(h: &[Q; 3]) -> [Q; 2] {
    [&h[0] / &h[2], &h[1] / &h[2]]
}

fn to_f64(v: &Q) -> f64 {
    v.to_f64().unwrap_or(f64::NAN)
}

/// Curved operation loops must be full-height removals: the collar is built
/// on one material side only.
pub(crate) fn check_one_sided(sketch: &Sketch) -> Result<(), &'static str> {
    for op in &sketch.operations {
        if is_curved(&op.contour.spans)
            && (op.add || !op.z[0].is_zero() || op.z[1] != sketch.height)
        {
            return Err("curved_skeleton_two_sided_curved_loop_unsupported");
        }
    }
    Ok(())
}

/// Largest admissible planner scale `k = lcm(z denominators) * 2^m`.
pub(crate) fn choose_scale(sketch: &Sketch) -> Result<BigInt, &'static str> {
    let mut base = BigInt::one();
    let mut heights = vec![sketch.height.clone()];
    for op in &sketch.operations {
        heights.extend(op.z.iter().cloned());
    }
    for h in &heights {
        base = base.lcm(h.denom());
    }
    let mut extent = sketch.height.clone();
    for spans in loops(sketch) {
        for span in spans {
            for c in &span.controls {
                for v in euclid(c) {
                    if v.abs() > extent {
                        extent = v.abs();
                    }
                }
            }
        }
    }
    let range = q_int(PLANNER_RANGE);
    let fits = |k: &BigInt| Q::from_integer(k.clone()) * &extent <= range;
    if !fits(&base) {
        return Err("curved_skeleton_extent_exceeds_planner_range");
    }
    let mut k = base;
    for _ in 0..MAX_SCALE_DOUBLINGS {
        let doubled = &k * 2;
        if !fits(&doubled) {
            break;
        }
        k = doubled;
    }
    Ok(k)
}

fn round_half_up(v: &Q) -> BigInt {
    (v + Q::new(BigInt::one(), BigInt::from(2)))
        .floor()
        .to_integer()
}

fn to_i32(v: &BigInt) -> Result<i32, &'static str> {
    v.to_i32().ok_or("curved_skeleton_planner_coordinate_range")
}

fn scaled_integer(v: &Q, k: &BigInt) -> Result<i32, &'static str> {
    let s = v * Q::from_integer(k.clone());
    if !s.is_integer() {
        return Err("curved_skeleton_value_not_on_planner_grid");
    }
    to_i32(&s.to_integer())
}

/// Exact scaled polygon of a loop made of exact integer-millimetre lines.
fn exact_polygon(spans: &[Span], k: &BigInt) -> Result<Vec<[i32; 2]>, &'static str> {
    spans
        .iter()
        .map(|s| {
            let p = euclid(&s.controls[0]);
            Ok([scaled_integer(&p[0], k)?, scaled_integer(&p[1], k)?])
        })
        .collect()
}

/// Twice the signed area of the exact endpoint polygon (positive: CCW).
pub(crate) fn orientation(spans: &[Span]) -> Q {
    let p: Vec<[Q; 2]> = spans.iter().map(|s| euclid(&s.controls[0])).collect();
    let n = p.len();
    (0..n)
        .map(|i| &p[i][0] * &p[(i + 1) % n][1] - &p[(i + 1) % n][0] * &p[i][1])
        .sum()
}

/// Material lies to the left of the loop direction (`true` for a
/// counterclockwise outer loop, `false` for a counterclockwise hole).
pub(crate) fn material_left(l: usize, spans: &[Span]) -> bool {
    (l == 0) == orientation(spans).is_positive()
}

/// Offset polygon on the material side of a curved loop: one vertex per span
/// joint, moved along the bisector normal by a band width plus twice the
/// largest control deviation of the adjacent spans on that side. This only
/// places vertices; acceptance is decided by exact certificates.
fn offset_polygon(spans: &[Span], left: bool, k: &BigInt, factor: f64) -> Option<Vec<[i32; 2]>> {
    let scale = to_f64(&Q::from_integer(k.clone()));
    let pts: Vec<[f64; 2]> = spans
        .iter()
        .map(|s| euclid(&s.controls[0]).map(|v| to_f64(&v)))
        .collect();
    let n = pts.len();
    let chord = |i: usize| {
        let (a, b) = (pts[i], pts[(i + 1) % n]);
        [b[0] - a[0], b[1] - a[1]]
    };
    let min_chord = (0..n)
        .map(|i| chord(i)[0].hypot(chord(i)[1]))
        .fold(f64::INFINITY, f64::min);
    let band = factor * min_chord;
    let sign = if left { 1.0 } else { -1.0 };
    let deviation: Vec<f64> = (0..n)
        .map(|i| {
            let (a, d) = (pts[i], chord(i));
            let len = d[0].hypot(d[1]);
            spans[i].controls.iter().fold(0.0_f64, |m, h| {
                let p = euclid(h).map(|v| to_f64(&v));
                m.max(sign * (d[0] * (p[1] - a[1]) - d[1] * (p[0] - a[0])) / len)
            })
        })
        .collect();
    let polygon: Vec<[i32; 2]> = (0..n)
        .map(|i| {
            let normal = |d: [f64; 2]| {
                let len = d[0].hypot(d[1]);
                [-d[1] / len, d[0] / len]
            };
            let (n0, n1) = (normal(chord((i + n - 1) % n)), normal(chord(i)));
            let m = [n0[0] + n1[0], n0[1] + n1[1]];
            let len = m[0].hypot(m[1]);
            let unit = if len > 1e-9 {
                [m[0] / len, m[1] / len]
            } else {
                n1
            };
            let cosine = (unit[0] * n1[0] + unit[1] * n1[1]).max(0.25);
            let reach = (band + 2.0 * deviation[(i + n - 1) % n].max(deviation[i])) / cosine;
            [
                ((pts[i][0] + sign * reach * unit[0]) * scale).round() as i32,
                ((pts[i][1] + sign * reach * unit[1]) * scale).round() as i32,
            ]
        })
        .collect();
    let distinct: BTreeSet<_> = polygon.iter().collect();
    (band * scale >= 2.0 && distinct.len() == n).then_some(polygon)
}

/// Planner polygon of every loop: exact loops verbatim, curved loops offset.
pub(crate) fn planner_polygons(
    sketch: &Sketch,
    k: &BigInt,
    factor: f64,
) -> Result<Option<Vec<Vec<[i32; 2]>>>, &'static str> {
    let mut result = Vec::new();
    for (l, spans) in loops(sketch).into_iter().enumerate() {
        if is_curved(spans) {
            match offset_polygon(spans, material_left(l, spans), k, factor) {
                Some(p) => result.push(p),
                None => return Ok(None),
            }
        } else {
            result.push(exact_polygon(spans, k)?);
        }
    }
    Ok(Some(result))
}

/// Polygon planner job with per-edge lineage (`s{loop}_{edge}`).
pub(crate) fn job(
    sketch: &Sketch,
    polygons: &[Vec<[i32; 2]>],
    k: &BigInt,
) -> Result<SketchLayers, &'static str> {
    let ids = |l: usize| {
        (0..polygons[l].len())
            .map(|s| internal_entity(l, s))
            .collect::<Vec<_>>()
    };
    let mut cuts = Vec::new();
    for (i, op) in sketch.operations.iter().enumerate() {
        cuts.push((
            SketchLoop {
                id: internal_loop(i + 1),
                vertices: polygons[i + 1].clone(),
            },
            [scaled_integer(&op.z[0], k)?, scaled_integer(&op.z[1], k)?],
        ));
    }
    Ok(SketchLayers {
        outer: SketchLoop {
            id: internal_loop(0),
            vertices: polygons[0].clone(),
        },
        cuts,
        guides: Vec::new(),
        height: scaled_integer(&sketch.height, k)?,
        force_triangulation: false,
        operations: Some(sketch.operations.iter().map(|o| o.add).collect()),
        shift: [0, 0],
        strategy: PlannerStrategy::Automatic,
        lineage: Some(SketchLineageInput {
            base_operation_id: sketch.base_operation_id.clone(),
            outer_entity_ids: ids(0),
            operation_ids: sketch
                .operations
                .iter()
                .map(|o| o.operation_id.clone())
                .collect(),
            operation_entity_ids: (1..polygons.len()).map(ids).collect(),
        }),
    })
}

/// Curve parameter whose point projects onto the chord at fraction `lambda`.
/// A placement choice only; the exact point is evaluated at a dyadic value.
fn foot_parameter(controls: &[[Q; 3]], lambda: &Q) -> Q {
    let pts: Vec<[f64; 3]> = controls
        .iter()
        .map(|h| [to_f64(&h[0]), to_f64(&h[1]), to_f64(&h[2])])
        .collect();
    let eval = |t: f64| {
        let mut work = pts.clone();
        for level in 1..work.len() {
            for i in 0..work.len() - level {
                for c in 0..3 {
                    work[i][c] = work[i][c] * (1.0 - t) + work[i + 1][c] * t;
                }
            }
        }
        [work[0][0] / work[0][2], work[0][1] / work[0][2]]
    };
    let (a, b) = (eval(0.0), eval(1.0));
    let d = [b[0] - a[0], b[1] - a[1]];
    let norm = d[0] * d[0] + d[1] * d[1];
    let target = to_f64(lambda);
    let fraction = |t: f64| {
        let c = eval(t);
        ((c[0] - a[0]) * d[0] + (c[1] - a[1]) * d[1]) / norm
    };
    let (mut lo, mut hi) = (0.0_f64, 1.0_f64);
    for _ in 0..60 {
        let mid = 0.5 * (lo + hi);
        if fraction(mid) < target {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    let t = 0.5 * (lo + hi);
    if !t.is_finite() || t <= 0.0 || t >= 1.0 {
        return lambda.clone();
    }
    Q::new(
        BigInt::from((t * (1u64 << 52) as f64).round() as i64),
        BigInt::from(1u64 << 52),
    )
}

/// Order-preserving dyadic parameters strictly inside `(0, 1)`.
fn dyadic(values: &[Q]) -> Result<Vec<Q>, &'static str> {
    for bits in MIN_DYADIC_BITS..=MAX_DYADIC_BITS {
        let unit = Q::from_integer(BigInt::one() << bits);
        let rounded: Vec<Q> = values
            .iter()
            .map(|v| Q::from_integer(round_half_up(&(v * &unit))) / &unit)
            .collect();
        let mut chain = vec![Q::zero()];
        chain.extend(rounded.iter().cloned());
        chain.push(Q::one());
        if chain.windows(2).all(|w| w[0] < w[1]) {
            return Ok(rounded);
        }
    }
    Err("curved_skeleton_collar_splits_not_separable")
}

/// Homogeneous Coons net (index `i * (q + 1) + j`) from four oriented sides.
pub(crate) fn coons(
    rows: [Vec<[Q; 3]>; 2],
    columns: [Vec<[Q; 3]>; 2],
) -> Result<(usize, usize, Vec<[Q; 3]>), &'static str> {
    let p = rows.iter().map(|r| r.len() - 1).max().unwrap();
    let q = columns.iter().map(|c| c.len() - 1).max().unwrap();
    let [r0, r1] = [elevate(&rows[0], p)?, elevate(&rows[1], p)?];
    let [c0, c1] = [elevate(&columns[0], q)?, elevate(&columns[1], q)?];
    let corners = [&r0[0], &r0[p], &r1[0], &r1[p]];
    if *corners[0] != c0[0] || *corners[1] != c1[0] || *corners[2] != c0[q] || *corners[3] != c1[q]
    {
        return Err("curved_skeleton_cell_corner_mismatch");
    }
    let mut net = Vec::with_capacity((p + 1) * (q + 1));
    for i in 0..=p {
        let u = Q::new(BigInt::from(i), BigInt::from(p));
        for j in 0..=q {
            let v = Q::new(BigInt::from(j), BigInt::from(q));
            let (iu, iv) = (Q::one() - &u, Q::one() - &v);
            net.push(std::array::from_fn(|c| {
                &iv * &r0[i][c] + &v * &r1[i][c] + &iu * &c0[j][c] + &u * &c1[j][c]
                    - &iu * &iv * &corners[0][c]
                    - &u * &iv * &corners[1][c]
                    - &iu * &v * &corners[2][c]
                    - &u * &v * &corners[3][c]
            }));
        }
    }
    Ok((p, q, net))
}

/// Clear denominators and the common factor of one block net, exactly.
pub(crate) fn integral(controls: &[[Q; 4]]) -> Result<Vec<[i64; 4]>, &'static str> {
    let mut denominator = BigInt::one();
    for c in controls {
        for v in c {
            denominator = denominator.lcm(v.denom());
        }
    }
    let ints: Vec<[BigInt; 4]> = controls
        .iter()
        .map(|c| {
            std::array::from_fn(|i| (&c[i] * Q::from_integer(denominator.clone())).to_integer())
        })
        .collect();
    let mut divisor = BigInt::zero();
    for c in &ints {
        for v in c {
            divisor = divisor.gcd(v);
        }
    }
    if divisor.is_zero() {
        return Err("curved_skeleton_zero_control_net");
    }
    ints.iter()
        .map(|c| {
            let mut out = [0i64; 4];
            for i in 0..4 {
                out[i] = (&c[i] / &divisor)
                    .to_i64()
                    .ok_or("curved_skeleton_coefficient_overflow")?;
            }
            Ok(out)
        })
        .collect()
}

/// Planner block in millimetres (the planner works on the scaled grid).
pub(crate) fn unscale(block: &BracketBlock, k: &BigInt) -> Result<BracketBlock, &'static str> {
    let kq = Q::from_integer(k.clone());
    let controls: Vec<[Q; 4]> = block
        .controls
        .iter()
        .map(|h| [q_int(h[0]), q_int(h[1]), q_int(h[2]), q_int(h[3]) * &kq])
        .collect();
    Ok(BracketBlock {
        id: block.id.clone(),
        degrees: block.degrees,
        controls: integral(&controls)?,
    })
}

/// Global planner z levels in millimetres.
fn levels(planned: &[BracketBlock], k: &BigInt) -> Vec<Q> {
    let kq = Q::from_integer(k.clone());
    let set: BTreeSet<Q> = planned
        .iter()
        .flat_map(|b| b.controls.iter().map(|h| q_int(h[2]) / q_int(h[3]) / &kq))
        .collect();
    set.into_iter().collect()
}

fn inside(polygon: &[[Q; 2]], p: &[Q; 2]) -> bool {
    let mut crossings = false;
    for i in 0..polygon.len() {
        let (a, b) = (&polygon[i], &polygon[(i + 1) % polygon.len()]);
        if (a[1] > p[1]) != (b[1] > p[1]) {
            let t = (&p[1] - &a[1]) / (&b[1] - &a[1]);
            if &a[0] + t * (&b[0] - &a[0]) > p[0] {
                crossings = !crossings;
            }
        }
    }
    crossings
}

/// Operations whose loops contain loop `l` (exact endpoint polygons), in
/// history order.
pub(crate) fn ancestors(sketch: &Sketch, l: usize) -> Vec<usize> {
    let polygons: Vec<Vec<[Q; 2]>> = loops(sketch)
        .iter()
        .map(|spans| spans.iter().map(|s| euclid(&s.controls[0])).collect())
        .collect();
    let probe = &polygons[l][0];
    (0..sketch.operations.len())
        .filter(|&i| i + 1 != l && inside(&polygons[i + 1], probe))
        .collect()
}

/// Material state of the collar region of a loop on the layer `[a, b]`.
fn material(sketch: &Sketch, chain: &[usize], a: &Q, b: &Q) -> bool {
    let mid = (a + b) / Q::from_integer(BigInt::from(2));
    let mut state = true;
    for &i in chain {
        let op = &sketch.operations[i];
        if op.z[0] < mid && mid < op.z[1] {
            state = op.add;
        }
    }
    state
}

/// Exterior candidate side of a collar block.
#[derive(Clone, Debug)]
pub(crate) enum CollarSide {
    Curve { key: SpanKey, params: [Q; 2] },
    Cap { loop_index: usize, height: Q },
}

pub(crate) struct Collar {
    pub blocks: Vec<BracketBlock>,
    pub sides: BTreeMap<BlockSide, CollarSide>,
    pub failed: BTreeSet<SpanKey>,
    pub lower_bound: f64,
}

/// Planner vertices strictly inside each scaled polygon edge, by fraction.
fn edge_points(polygon: &[[i32; 2]], planned: &[BracketBlock]) -> Vec<Vec<(Q, [Q; 2])>> {
    let points: BTreeSet<[Q; 2]> = planned
        .iter()
        .flat_map(|b| {
            b.controls
                .iter()
                .map(|h| [q_int(h[0]) / q_int(h[3]), q_int(h[1]) / q_int(h[3])])
        })
        .collect();
    let n = polygon.len();
    (0..n)
        .map(|e| {
            let a = polygon[e].map(|v| q_int(v.into()));
            let b = polygon[(e + 1) % n].map(|v| q_int(v.into()));
            let d = [&b[0] - &a[0], &b[1] - &a[1]];
            let norm = &d[0] * &d[0] + &d[1] * &d[1];
            let mut found: Vec<(Q, [Q; 2])> = points
                .iter()
                .filter_map(|p| {
                    let cross = &d[0] * (&p[1] - &a[1]) - &d[1] * (&p[0] - &a[0]);
                    let mu = (&d[0] * (&p[0] - &a[0]) + &d[1] * (&p[1] - &a[1])) / &norm;
                    (cross.is_zero() && mu.is_positive() && mu < Q::one()).then(|| (mu, p.clone()))
                })
                .collect();
            found.sort_by(|x, y| x.0.cmp(&y.0));
            found
        })
        .collect()
}

/// One collar cell before lifting: oriented curve parameters and its net.
struct CollarCell {
    span: SpanKey,
    params: [Q; 2],
    degree: usize,
    net: Vec<[Q; 3]>,
}

/// Collar cells of one span, split at the planner vertices on its offset edge.
fn span_cells(
    span: &Span,
    key: SpanKey,
    left: bool,
    feet: &[[Q; 3]],
    splits: &[Q],
) -> Result<Vec<CollarCell>, &'static str> {
    let mut params = vec![Q::zero()];
    params.extend(dyadic(splits)?);
    params.push(Q::one());
    let mut cells = Vec::with_capacity(params.len() - 1);
    for i in 0..params.len() - 1 {
        let (mut ta, mut tb) = (params[i].clone(), params[i + 1].clone());
        let (mut pa, mut pb) = (feet[i].clone(), feet[i + 1].clone());
        if !left {
            std::mem::swap(&mut ta, &mut tb);
            std::mem::swap(&mut pa, &mut pb);
        }
        let (lo, hi) = if ta < tb { (&ta, &tb) } else { (&tb, &ta) };
        let mut curve = restrict(&span.controls, lo, hi)?;
        if ta > tb {
            curve.reverse();
        }
        let (ca, cb) = (evaluate(&span.controls, &ta), evaluate(&span.controls, &tb));
        let (degree, _, net) = coons(
            [curve, vec![pa.clone(), pb.clone()]],
            [vec![ca, pa], vec![cb, pb]],
        )?;
        if degree > 5 {
            return Err("curved_skeleton_degree_budget");
        }
        cells.push(CollarCell {
            span: key,
            params: [ta, tb],
            degree,
            net,
        });
    }
    Ok(cells)
}

/// Lift one collar cell onto a material layer and certify it.
fn place(
    cell: &CollarCell,
    id: String,
    z: &[Q; 2],
    loop_index: usize,
    result: &mut Collar,
) -> Result<(), &'static str> {
    let mut controls = Vec::with_capacity(cell.net.len() * 2);
    for h in &cell.net {
        for level in z {
            controls.push([h[0].clone(), h[1].clone(), level * &h[2], h[2].clone()]);
        }
    }
    let positive = cell.net.iter().all(|h| h[2].is_positive());
    let controls = integral(&controls)?;
    let degrees = [cell.degree, 1, 1];
    let certificate =
        crate::spatial_certificate::certify_spatial(degrees, &controls, Default::default());
    match certificate.determinant_lower_bound_mm3 {
        Some(bound) if positive && bound > 0.0 => {
            result.lower_bound = result.lower_bound.min(bound)
        }
        _ => {
            result.failed.insert(cell.span);
            return Ok(());
        }
    }
    result.sides.insert(
        BlockSide {
            block: id.clone(),
            axis: 1,
            upper: false,
        },
        CollarSide::Curve {
            key: cell.span,
            params: cell.params.clone(),
        },
    );
    for (upper, height) in [(false, &z[0]), (true, &z[1])] {
        result.sides.insert(
            BlockSide {
                block: id.clone(),
                axis: 2,
                upper,
            },
            CollarSide::Cap {
                loop_index,
                height: height.clone(),
            },
        );
    }
    result.blocks.push(BracketBlock {
        id,
        degrees,
        controls,
    });
    Ok(())
}

/// Build the collar blocks of every curved loop.
pub(crate) fn collars(
    sketch: &Sketch,
    polygons: &[Vec<[i32; 2]>],
    k: &BigInt,
    planned: &[BracketBlock],
) -> Result<Collar, &'static str> {
    let kq = Q::from_integer(k.clone());
    let z = levels(planned, k);
    let mut result = Collar {
        blocks: Vec::new(),
        sides: BTreeMap::new(),
        failed: BTreeSet::new(),
        lower_bound: f64::INFINITY,
    };
    for (l, spans) in loops(sketch).into_iter().enumerate() {
        if !is_curved(spans) {
            continue;
        }
        let chain = ancestors(sketch, l);
        let layers: Vec<[Q; 2]> = z
            .windows(2)
            .filter(|w| material(sketch, &chain, &w[0], &w[1]))
            .map(|w| [w[0].clone(), w[1].clone()])
            .collect();
        let points = edge_points(&polygons[l], planned);
        let n = spans.len();
        let corner = |v: [i32; 2]| [q_int(v[0].into()) / &kq, q_int(v[1].into()) / &kq, Q::one()];
        for (s, span) in spans.iter().enumerate() {
            let splits: Vec<Q> = points[s]
                .iter()
                .map(|(mu, _)| foot_parameter(&span.controls, mu))
                .collect();
            let mut feet = vec![corner(polygons[l][s])];
            feet.extend(
                points[s]
                    .iter()
                    .map(|(_, p)| [&p[0] / &kq, &p[1] / &kq, Q::one()]),
            );
            feet.push(corner(polygons[l][(s + 1) % n]));
            let cells = span_cells(span, (l, s), material_left(l, spans), &feet, &splits)?;
            for (i, cell) in cells.iter().enumerate() {
                for (layer, levels) in layers.iter().enumerate() {
                    place(
                        cell,
                        format!("collar{l}_{s}_{i}_{layer}"),
                        levels,
                        l,
                        &mut result,
                    )?;
                }
            }
        }
    }
    Ok(result)
}
