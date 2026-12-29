//! Two full drills on different opposite face pairs. Use the common
//! normal as station coordinate. In each section a round drill removes
//! a strip between parallel lines. The two families can meet at any
//! angle with certified order. Continue the centre line across missing
//! strips so every adjacent chart shares a complete trace.
use super::*;
use crate::{
    curved_skeleton::{profile_loop, Loop},
    exact::vector::{cross3_q, dot3_q},
    section_patches::transverse_profile::{paired_stations, Station},
};

type V = [Q; 3];
struct Bore {
    id: String,
    base: V,
    dir: V,
    radius: Q,
}
struct Wall {
    origin: Q,
    slope: Q,
    change: Q,
    width: Q,
}
struct Frame {
    normal: V,
    origin: Q,
    scale: Q,
    step: Q,
    walls: [Wall; 2],
    stock: Bounds,
    lattice: Q,
    shift: usize,
}

fn norm(v: &V) -> Result<(Q, Q)> {
    sqrt_enclosure(&dot3_q(v, v), 40)
}

impl Bore {
    fn new(command: &Json, shift: usize, k: usize) -> Result<Self> {
        let f = command.field("params")?.field("feature")?;
        let mut dir = vector(f)?;
        let mut base = xyz(f.field("base")?)?;
        dir.rotate_left(shift);
        base.rotate_left(shift);
        let divisor = dir[k].clone();
        if divisor.is_zero() {
            return Err("parallel to drill entry plane");
        }
        Ok(Self {
            id: owner(command)?,
            base,
            dir: dir.map(|d| d / &divisor),
            radius: raw_literal(f.field("radius")?)?,
        })
    }
    fn wall(&self, n: &V, i: usize) -> Result<(Wall, Q)> {
        // The ordinate g.p is constant along this tool. Project g onto
        // n.p=constant to recover the true in-plane distance scale.
        let mut g = [Q::zero(), Q::zero(), Q::zero()];
        g[i] = Q::one();
        let slope = self.dir[i].clone();
        g[3 - i] = -&slope;
        let change = dot3_q(&g, n) / dot3_q(n, n);
        let (width, hi) = norm(&std::array::from_fn(|j| &g[j] - &change * &n[j]))?;
        if !width.is_positive() {
            return Err("degenerate transverse drill projection");
        }
        let error = &self.radius * (hi - &width) / &width;
        let origin = dot3_q(&g, &self.base) - &change * dot3_q(n, &self.base);
        Ok((
            Wall {
                origin,
                slope,
                change,
                width,
            },
            error,
        ))
    }
    fn profile(&self, x: Q, scale: &Q) -> Result<(Loop, String)> {
        let entities = circle([x, Q::zero()], scale * &self.radius, &self.id)?;
        let recipe = object([
            ("id", string(format!("{}/loop-0", self.id))),
            ("nurbs_entities", entities),
        ]);
        Ok((profile_loop(&recipe)?, self.id.clone()))
    }
}

impl Frame {
    // At each Bernstein control solve the two active affine equations.
    // The two outer sides use the corresponding stock equation instead.
    fn corner(&self, x: &Q, values: [Option<Q>; 2], sides: [usize; 2]) -> Result<[Q; 4]> {
        let q = &self.origin + &self.step * x;
        let [[a, b], [c, d]] = [0, 1].map(|i| {
            let w = &self.walls[i];
            match &values[i] {
                None => [self.stock[i + 1][sides[i]].clone(), Q::zero()],
                Some(t) => [
                    &w.origin + &w.change * &q + &w.width * t / &self.scale,
                    w.slope.clone(),
                ],
            }
        });
        let det = Q::one() - &b * &d;
        if !det.is_positive() {
            return Err("reversed transverse strip order");
        }
        let y = (&a + &b * &c) / &det;
        let z = (&c + &d * &a) / det;
        let mut p = [
            q - &self.normal[1] * &y - &self.normal[2] * &z,
            y,
            z,
            Q::one(),
        ];
        // Normalized host directions routinely have long decimal tails.
        // Round the assembled point once, independently of chart identity.
        // The same exact point on any interface gets the very same value.
        for k in 0..3 {
            if k != 0 && values[k - 1].is_none() {
                continue; // retain the original stock plane exactly
            }
            p[k] = (&p[k] * &self.lattice).round() / &self.lattice;
            if p[k] <= self.stock[k][0] || p[k] >= self.stock[k][1] {
                return Err("tilted section leaves the stock or crosses a corner");
            }
        }
        p[..3].rotate_right(self.shift);
        Ok(p)
    }

    fn patch(
        &self,
        r: &Station,
        index: usize,
        side: [usize; 2],
        end: Option<usize>,
    ) -> Result<WideNurbsVolume> {
        let mut net = vec![];
        let last = r.x.len() - 1;
        let degree = if end.is_some() { 1 } else { 3 };
        let count = if end.is_some() { 2 } else { last + 1 };
        for j in 0..count {
            let at = end.map_or(j, |e| e * last);
            for y in 0..2 {
                for z in 0..2 {
                    let v = [0, 1].map(|i| {
                        if [y, z][i] == side[i] {
                            None
                        } else {
                            Some(
                                r.walls[1 - i]
                                    .as_ref()
                                    .map_or_else(Q::zero, |pair| pair[side[i]][at].clone()),
                            )
                        }
                    });
                    let mut p = self.corner(&r.x[at], v, side)?;
                    if let Some(e) = end {
                        if j == e {
                            p[self.shift] = self.stock[0][e].clone();
                        }
                    }
                    net.push(p);
                }
            }
        }
        let spans = (count - 1) / degree;
        let mut knots = vec![];
        for j in 0..=spans {
            knots.extend(vec![
                Ratio::new(j as i128, spans as i128)?;
                degree + usize::from(j == 0 || j == spans)
            ]);
        }
        let unit = vec![Ratio::zero(), Ratio::zero(), Ratio::one(), Ratio::one()];
        WideNurbsVolume::from_exact(
            format!("station/{index}"),
            [degree, 1, 1],
            [knots, unit.clone(), unit],
            [count, 2, 2],
            &net,
        )
        .map_err(|_| "tilted crossing exceeds wide storage")
    }
}

fn connect(
    body: &mut WideNurbsBody,
    rows: &[Station],
    frame: &Frame,
    ids: [&str; 3],
) -> Result<()> {
    let last = rows.len() + 1;
    for step in 0..=last {
        let row = &rows[step.saturating_sub(1).min(rows.len() - 1)];
        let end = if step == 0 {
            Some(0)
        } else if step == last {
            Some(1)
        } else {
            None
        };
        for side in [[0, 0], [0, 1], [1, 0], [1, 1]] {
            let i = body.parents.len();
            let patch = frame.patch(row, i, side, end)?;
            let id = patch.id.clone();
            body.parents.push(patch);
            for k in 0..3 {
                for high in [false, true] {
                    let face = region(&id, k, high);
                    let owner = if k == 0 {
                        if step == if high { last } else { 0 } {
                            Some(ids[0])
                        } else {
                            None
                        }
                    } else if side[k - 1] == high as usize {
                        Some(ids[0])
                    } else if end.is_none() && row.walls[2 - k].is_some() {
                        Some(ids[3 - k])
                    } else {
                        None
                    };
                    if let Some(op) = owner {
                        let role = if op == ids[0] {
                            "stock"
                        } else {
                            "through_wall"
                        };
                        body.boundary_regions.push(DesignBoundaryRegion {
                            region: face,
                            feature: format!("feature/{op}/{role}"),
                            lineage: object([("operation_id", string(op)), ("role", string(role))]),
                            metadata: object([]),
                        });
                    } else if !high {
                        let prev = i - [4, 2, 1][k];
                        body.interfaces.push(VolumeInterface {
                            first: region(&body.parents[prev].id, k, true),
                            second: face,
                            orientation: Orientation {
                                swap: false,
                                flip_first: false,
                                flip_second: false,
                            },
                        });
                    }
                }
            }
        }
    }
    body.validate_structure()?;
    body.validate_interface_orientation()?;
    if !certify_vertex_spans(body)?.is_empty() {
        return Err("singular tilted crossing");
    }
    Ok(())
}

pub(super) fn build(
    stock: &Bounds,
    block: &Json,
    a: (&Json, usize),
    b: (&Json, usize),
) -> Result<Spatial> {
    let shift = (0..3)
        .find(|i| *i != a.1 && *i != b.1)
        .ok_or("missing stock axis")?;
    let (a, b) = if a.1 == (shift + 1) % 3 {
        (a, b)
    } else {
        (b, a)
    };
    let a = Bore::new(a.0, shift, 1)?;
    let b = Bore::new(b.0, shift, 2)?;
    let cross = cross3_q(&a.dir, &b.dir);
    if !cross[0].is_positive() {
        return Err("parallel or reversed drill frame");
    }
    let normal = cross.clone().map(|v| v / &cross[0]);
    let (length, max) = norm(&normal)?;
    let origin = dot3_q(&normal, &a.base);
    let offset = dot3_q(&normal, &b.base) - &origin;
    let (y, ey) = b.wall(&normal, 1)?;
    let (z, ez) = a.wall(&normal, 2)?;
    let limit = Q::new(APPROX.numerator.into(), APPROX.denominator.into());
    let bound = (a.radius.clone().min(b.radius.clone())
        * Q::new(
            COLUMN_RELATIVE.numerator.into(),
            COLUMN_RELATIVE.denominator.into(),
        ))
    .min(limit.clone());
    let scale = &limit * Q::from_integer(4.into()) / &bound;
    let step = &length / &scale;
    let grid = Q::from_integer(crate::tolerance::QUANTUM.denominator.into());
    let bx = (&offset * &grid / &step).round() / &grid;
    // The control nets are polynomial. The partition of unity bounds
    // the whole displacement by the largest control displacement,
    // at most sqrt(3)/(2*lattice). Keep guard digits near strip ends.
    let lattice = (&grid / &bound).ceil();
    // Rounding the second centre must preserve the order of the four
    // extreme generators. At external tangency two removed strips would
    // touch with no intervening material.
    let distance2 = offset.pow(2) / dot3_q(&normal, &normal);
    let fitted2 = (&bx / &scale).pow(2);
    for gap in [
        (&a.radius + &b.radius).pow(2),
        (&a.radius - &b.radius).pow(2),
    ] {
        if distance2.cmp(&gap) != fitted2.cmp(&gap) {
            return Err("uncertified drill projection order");
        }
    }
    if distance2 == (&a.radius + &b.radius).pow(2) {
        return Err("externally tangent oblique drills");
    }
    let err = (&offset - &bx * &step).abs() / &length
        + (&max - &length) * a.radius.clone().max(b.radius.clone()) / &length
        + ey.max(ez);
    if err + &limit / &scale + Q::one() / &lattice > bound {
        return Err("uncertified oblique section distance");
    }
    let profiles = [a.profile(Q::zero(), &scale)?, b.profile(bx, &scale)?];
    let rows = paired_stations(profiles)?;
    let mut ranges = stock.clone();
    ranges.rotate_left(shift);
    let frame = Frame {
        normal,
        origin,
        scale,
        step,
        walls: [y, z],
        stock: ranges,
        lattice,
        shift,
    };
    let mut body = WideNurbsBody {
        parents: vec![],
        interfaces: vec![],
        boundary_regions: vec![],
        embedded_edges: vec![],
    };
    connect(&mut body, &rows, &frame, [&owner(block)?, &a.id, &b.id])?;
    Ok(Spatial {
        body,
        method: SpatialMethod::Skew { bound },
    })
}
