//! The strip has one parent per sector. The two complementary prisms
//! use one parent per quad, with y knots at exactly the strip stations.
use super::{Arc, Certified, Exit, Proof, Result, Side, Strip, MAX_EXTRACTED_CELLS};
use crate::{
    analysis_annulus::q,
    analysis_recipe::trace,
    constraint_system::Ratio,
    exact::{
        bezier::Q,
        planar::{lerp, Point},
        sweep,
    },
    incidence::Orientation,
    json::object,
    nurbs_body::{codec::text, DesignBoundaryRegion, NurbsBody},
    nurbs_interface::{BoundaryRegion, VolumeInterface},
    nurbs_volume::NurbsVolume,
    section_patches::{
        native::{knots, lineage, ratio},
        through_cut::worldize_pocket_volume,
    },
    tolerance::SHARED_MAX_KAPPA,
};
use std::collections::BTreeSet;

type Face = (usize, bool);
const ENTRY: Face = (2, false);
const EXIT: Face = (0, false);
const BOTTOM: Face = (2, true);

pub(super) fn side(p: &NurbsVolume, axis: usize, upper: bool) -> Result<BoundaryRegion> {
    BoundaryRegion::whole(p, axis, upper).map_err(|_| "invalid side exit region")
}

pub(super) fn parent(
    id: String,
    degree: [usize; 3],
    knots: [Vec<Ratio>; 3],
    net: &[[Q; 4]],
) -> Result<NurbsVolume> {
    let shape = std::array::from_fn(|i| knots[i].len() - degree[i] - 1);
    NurbsVolume::from_exact(id, degree, knots, shape, net)
        .map_err(|_| "side exit exceeds native control storage")
}

impl Certified {
    pub(super) fn link(
        &mut self,
        first: BoundaryRegion,
        second: BoundaryRegion,
        swap: bool,
        flip_first: bool,
        flip_second: bool,
    ) {
        self.body.interfaces.push(VolumeInterface {
            first,
            second,
            orientation: Orientation {
                swap,
                flip_first,
                flip_second,
            },
        });
    }
    pub(super) fn stock(&mut self, id: &str, region: BoundaryRegion, (axis, high): Face) {
        let owner = format!("axis_{axis}_{}", if high { "max" } else { "min" });
        self.body.boundary_regions.push(DesignBoundaryRegion {
            region,
            feature: format!("stock/{owner}"),
            lineage: lineage(id, "stock_face", Some(&owner)),
            metadata: object([]),
        });
    }
}

fn strip_parent(
    strip: &Strip,
    i: usize,
    arc: &Arc,
    side: &Side,
    layers: usize,
    proofs: &mut Vec<Proof>,
) -> Result<(NurbsVolume, Face)> {
    let a = &strip.corners[side.edge];
    let b = &strip.corners[(side.edge + 1) % strip.corners.len()];
    let [start, end] = side.bounds.each_ref().map(|t| lerp(a, b, t));
    // A clipped lift is polynomial on just one side of the separating
    // line. Check both boundaries of this sector in homogeneous space.
    let opposite = &start[0] + &end[0] > q(2) * &strip.limit;
    let wrong = |x: &Q| *x != strip.limit && (*x > strip.limit) != opposite;
    if wrong(&start[0]) || wrong(&end[0]) || arc.net.iter().any(|[x, _, w]| wrong(&(x / w))) {
        return Err("sector crosses first-hit seam");
    }
    let travel = opposite.then_some(&strip.limit);
    let pair = if strip.exit == Exit::Side {
        sweep::common
    } else {
        sweep::paired
    };
    let [inner, outer] = pair(&arc.net, &start, &end)?;
    let mid = inner
        .iter()
        .zip(&outer)
        .map(|(x, y)| std::array::from_fn(|k| (&x[k] + &y[k]) / q(2)))
        .collect();
    // The t=1/2 knot matches the midpoint of the two adjoining fills.
    // The same proof covers every unit span along this generator.
    let rows = [&inner, &mid, &outer];
    for layer in rows.windows(2) {
        let proof = sweep::certify_oblique(
            layer[0],
            layer[1],
            &strip.req.slope,
            &q(SHARED_MAX_KAPPA),
            layers,
            travel,
        )?;
        proofs.extend(std::iter::repeat_n(proof, layers));
    }
    let mut net = vec![];
    let stations: Vec<_> = (0..=layers).map(|k| q(k) / q(layers)).collect();
    for [x, y, w] in rows.into_iter().flatten() {
        let d = travel.map_or_else(|| x.clone(), |limit| limit * w);
        for t in &stations {
            net.push([x - t * &d, y.clone(), &strip.req.slope * t * &d, w.clone()]);
        }
    }
    let pair = knots(&[q(0), q(1) / q(2), q(1)], 1)?;
    let d = inner.len() - 1;
    let p = parent(
        format!("corridor_{i}"),
        [1, d, 1],
        [pair, knots(&[q(0), q(1)], d)?, knots(&stations, 1)?],
        &net,
    )?;
    Ok((p, if opposite { BOTTOM } else { EXIT }))
}

fn annulus(
    out: &mut Certified,
    strip: &Strip,
    arcs: &[Arc],
    sides: &[Side],
    layers: usize,
) -> Result<()> {
    for (i, (a, s)) in arcs.iter().zip(sides).enumerate() {
        let (p, exit) = strip_parent(strip, i, a, s, layers, &mut out.bounds)?;
        wall(out, &p, &strip.cycle, a)?;
        out.stock(strip.req.stock, side(&p, 2, false)?, ENTRY);
        out.stock(strip.req.stock, side(&p, 2, true)?, exit);
        if matches!(s.edge, 0 | 2) {
            out.stock(strip.req.stock, side(&p, 0, true)?, (1, s.edge == 2));
        }
        out.body.parents.push(p);
    }
    close_ring(out, arcs.len())
}

pub(super) fn wall(
    out: &mut Certified,
    p: &NurbsVolume,
    cycle: &super::Cycle,
    a: &Arc,
) -> Result<()> {
    let trace = trace(cycle, a.rail, a.chart, a.interval.clone());
    let mut metadata = vec![(
        "sketch_clock",
        object([
            (
                "endpoints",
                crate::json::Json::Array(
                    trace.interval.iter().map(|x| text(x.to_string())).collect(),
                ),
            ),
            ("ratio", text(trace.clock_ratio.to_string())),
        ]),
    )];
    if out.deviation > q(0) {
        metadata.push((
            "wall_approximation",
            object([
                (
                    "method",
                    text("homogeneous endpoint correction at isolated box edge roots"),
                ),
                (
                    "domain",
                    text("entire swept wall including first-hit traces"),
                ),
                ("bound_mm", text(out.deviation.to_string())),
            ]),
        ));
    }
    out.body.boundary_regions.push(DesignBoundaryRegion {
        region: side(p, 0, false)?,
        feature: format!("feature/{}/wall", trace.operation),
        lineage: lineage(&trace.operation, "through_wall", Some(&trace.entity)),
        metadata: crate::json::Json::Object(
            metadata
                .into_iter()
                .map(|(k, v)| (k.to_owned(), v))
                .collect(),
        ),
    });
    Ok(())
}

pub(super) fn close_ring(out: &mut Certified, count: usize) -> Result<()> {
    for i in 0..count {
        let p = &out.body.parents;
        out.link(
            side(&p[i], 1, true)?,
            side(&p[(i + 1) % count], 1, false)?,
            false,
            false,
            false,
        );
    }
    Ok(())
}

// In the x,z plane take consecutive CCW vertices. Each vertex receives
// the quad between its adjacent midpoints and the vertex mean. Sweep
// along y (the middle tensor axis), keeping the determinant positive.
fn prism(
    id: String,
    corners: [Point; 4],
    stations: &[Q],
    length: &Q,
    proofs: &mut Vec<Proof>,
) -> Result<NurbsVolume> {
    let [a, b, c, d] = corners.map(|[x, z]| [x, z, q(1)]);
    let rows = [vec![a, d], vec![b, c]];
    for s in stations.windows(2) {
        let dy = length * (&s[1] - &s[0]);
        proofs.push(sweep::certify(
            &rows[0],
            &rows[1],
            &dy,
            &q(SHARED_MAX_KAPPA),
        )?);
    }
    let mut net = vec![];
    for row in rows {
        for y in stations {
            for [x, z, w] in &row {
                net.push([x.clone(), y * length, z.clone(), w.clone()]);
            }
        }
    }
    let single = knots(&[q(0), q(1)], 1)?;
    parent(
        id,
        [1; 3],
        [single.clone(), knots(stations, 1)?, single],
        &net,
    )
}

// Only the first polygon edge meets the corridor. Its two halves are
// paired with opposite faces of the two incident vertex quads. The near
// edge follows the generator; the far edge and its y clock are reversed.
fn seam(out: &mut Certified, index: usize, base: usize, s: &Side, near: bool) -> Result<()> {
    let [lo, hi] = if near {
        [q(1) - &s.bounds[1], q(1) - &s.bounds[0]]
    } else {
        s.bounds.clone()
    };
    let half = ratio(&(q(1) / q(2)))?;
    for last in [false, true] {
        let mut a = side(&out.body.parents[index], 0, true)?;
        a.domain[1][usize::from(!last)] = half;
        let swap = near != last;
        let mut b = side(
            &out.body.parents[base + usize::from(!swap)],
            if swap { 2 } else { 0 },
            false,
        )?;
        b.domain[usize::from(swap)] = [ratio(&lo)?, ratio(&hi)?];
        out.link(a, b, swap, near, last);
    }
    Ok(())
}

/// Clip the rectangular section by the invariant X+Z/s of a ruling.
/// Start each fill with the shared edge, oppositely oriented. Walking
/// the stock boundary from the entry face gives the remaining vertices
/// in CCW order, regardless of which face is reached first.
fn section(strip: &Strip, near: bool) -> Vec<Point> {
    let [width, _, height] = &strip.req.size;
    let x = &strip.corners[usize::from(!near)][0];
    let travel = x.min(&strip.limit);
    let start = [x.clone(), q(0)];
    let end = [x - travel, &strip.req.slope * travel];
    let mut vertices = if near {
        vec![start, end]
    } else {
        vec![end, start]
    };
    // Strict strip margins exclude all four stock corners from the cut.
    let stock = [
        [width.clone(), q(0)],
        [width.clone(), height.clone()],
        [q(0), height.clone()],
        [q(0), q(0)],
    ];
    vertices.extend(
        stock
            .into_iter()
            .filter(|[u, z]| (u + z / &strip.req.slope < *x) == near),
    );
    vertices
}

/// Propagate the box plane of each uncut boundary segment.
fn stock_plane(a: &Point, b: &Point, size: &[Q; 3]) -> Result<Face> {
    for (i, axis) in [0, 2].into_iter().enumerate() {
        if a[i] == b[i] && (a[i] == q(0) || a[i] == size[axis]) {
            return Ok((axis, a[i] == size[axis]));
        }
    }
    Err("unowned section edge")
}

fn fill(out: &mut Certified, strip: &Strip, sides: &[Side], near: bool) -> Result<()> {
    let length = &strip.req.size[1];
    let vertices = section(strip, near);
    let n = vertices.len();
    let base = out.body.parents.len();
    let edge = if near { 3 } else { 1 };
    let contacts: Vec<_> = sides
        .iter()
        .enumerate()
        .filter(|(_, s)| s.edge == edge)
        .collect();
    let stations: Vec<_> = contacts
        .iter()
        .flat_map(|(_, s)| s.bounds.iter())
        .map(|y| if near { q(1) - y } else { y.clone() })
        .collect::<BTreeSet<_>>()
        .into_iter()
        .collect();
    if contacts.is_empty() || out.bounds.len() + contacts.len() * n > MAX_EXTRACTED_CELLS {
        return Err("side exit prism budget");
    }
    let center: Point = std::array::from_fn(|k| vertices.iter().map(|p| &p[k]).sum::<Q>() / q(n));
    let mid = |j| lerp(&vertices[j], &vertices[(j + 1) % n], &(q(1) / q(2)));
    for (i, vertex) in vertices.iter().enumerate() {
        let prev = (i + n - 1) % n;
        let p = prism(
            format!("fill_{edge}_{i}"),
            [vertex.clone(), mid(i), center.clone(), mid(prev)],
            &stations,
            length,
            &mut out.bounds,
        )?;
        for upper in [false, true] {
            out.stock(strip.req.stock, side(&p, 1, upper)?, (1, upper));
        }
        for (j, axis) in [(i, 2), (prev, 0)] {
            if j > 0 {
                let face = stock_plane(&vertices[j], &vertices[(j + 1) % n], &strip.req.size)?;
                out.stock(strip.req.stock, side(&p, axis, false)?, face);
            }
        }
        out.body.parents.push(p);
    }
    for i in 0..n {
        let p = &out.body.parents[base..];
        out.link(
            side(&p[i], 0, true)?,
            side(&p[(i + 1) % n], 2, true)?,
            true,
            false,
            false,
        );
    }
    for (i, s) in contacts {
        seam(out, i, base, s, near)?;
    }
    Ok(())
}

pub(super) fn build(
    strip: &Strip,
    arcs: &[Arc],
    sides: &[Side],
    layers: usize,
) -> Result<Certified> {
    let mut out = empty(strip.exit, strip.deviation.clone());
    annulus(&mut out, strip, arcs, sides, layers)?;
    for near in [true, false] {
        fill(&mut out, strip, sides, near)?;
    }
    finish(out, strip.req.frame)
}

pub(super) fn empty(exit: Exit, deviation: Q) -> Certified {
    Certified {
        body: NurbsBody {
            parents: vec![],
            interfaces: vec![],
            boundary_regions: vec![],
            embedded_edges: vec![],
        },
        bounds: vec![],
        exit,
        deviation,
    }
}

pub(super) fn finish(mut out: Certified, frame: &super::PocketFrame) -> Result<Certified> {
    for p in &mut out.body.parents {
        *p = worldize_pocket_volume(p, frame)?;
    }
    let report = out.body.validate_structure()?;
    out.body.validate_interface_orientation()?;
    if report.spans != out.bounds.len() {
        return Err("incomplete side exit proof");
    }
    Ok(out)
}
