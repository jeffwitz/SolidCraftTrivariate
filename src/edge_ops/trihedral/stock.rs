use super::*;
use crate::{
    exact::{polynomial::rational_sqrt, spline_tensor::index},
    json::Json,
};
use std::collections::BTreeMap;

pub(super) struct Stock<'a> {
    origin: Point,
    step: [Point; 3],
    pub limit: Point,
    pub faces: BTreeMap<(usize, bool), &'a DesignBoundaryRegion>,
}

fn coord(v: &WideNurbsVolume, corner: [bool; 3]) -> Point {
    let c = v.controls[index(
        v.shape,
        from_fn(|i| if corner[i] { v.shape[i] - 1 } else { 0 }),
    )];
    from_fn(|k| Q::new(c[k].into(), c[3].into()))
}
pub(super) fn ray(v: &WideNurbsVolume, corner: [bool; 3], axis: usize) -> Point {
    let mut other = corner;
    other[axis] = !other[axis];
    let (a, b) = (coord(v, corner), coord(v, other));
    from_fn(|i| &b[i] - &a[i])
}

struct Tile {
    lo: Point,
    hi: Point,
    // Source parameter axis to stock axis and direction.
    axes: [(usize, bool); 3],
}
impl Tile {
    fn read(v: &WideNurbsVolume, origin: &Point, step: &[Point; 3]) -> Result<Self> {
        if v.degrees != [1; 3] || v.controls.iter().any(|c| c[3] != v.controls[0][3]) {
            return Err("expected affine stock parents with uniform weights");
        }
        let base = coord(v, [false; 3]);
        let rays: [Point; 3] = from_fn(|k| ray(v, [false; 3], k));
        if dot3_q(&cross3_q(&rays[0], &rays[1]), &rays[2]) <= Q::zero() {
            return Err("invalid stock frame");
        }
        let mut axes = [(0, false); 3];
        let offset = from_fn(|k| &base[k] - &origin[k]);
        let mut lo: Point = from_fn(|k| dot3_q(&offset, &step[k]) / dot3_q(&step[k], &step[k]));
        let mut hi = lo.clone();
        for a in 0..3 {
            let mut active = (0..3).filter(|&k| !dot3_q(&rays[a], &step[k]).is_zero());
            let k = active.next().ok_or("empty stock interval")?;
            if active.next().is_some() {
                return Err("misaligned stock subdivision");
            }
            let delta = dot3_q(&rays[a], &step[k]) / dot3_q(&step[k], &step[k]);
            axes[a] = (k, delta.is_positive());
            if delta.is_negative() {
                lo[k] += delta;
            } else {
                hi[k] += delta;
            }
        }
        if lo.iter().any(Signed::is_negative) {
            return Err("selection is not a stock vertex");
        }
        // With degree one and constant weights the Greville points are
        // the breakpoints. This checks every span, including interior ones.
        for at in crate::exact::spline_tensor::coordinates(v.shape) {
            let h = v.controls[index(v.shape, at)];
            let mut p = base.clone();
            for a in 0..3 {
                let u = |i: usize| rational(v.knots[a][i]);
                let t = (u(at[a] + 1) - u(1)) / (u(v.shape[a]) - u(1));
                for k in 0..3 {
                    p[k] += &rays[a][k] * &t;
                }
            }
            if (0..3).any(|k| p[k] != Q::new(h[k].into(), h[3].into())) {
                return Err("stock span is not affine");
            }
        }
        Ok(Self { lo, hi, axes })
    }
}
impl<'a> Stock<'a> {
    pub fn read(
        body: &'a WideNurbsBody,
        id: &str,
        upper: [bool; 3],
        setback: Point,
    ) -> Result<Self> {
        body.validate_structure()?;
        body.validate_interface_orientation()?;
        if !body.embedded_edges.is_empty() || setback.iter().any(|r| !r.is_positive()) {
            return Err("expected unedited stock and strictly positive setbacks");
        }
        let v = body.parent(id)?;
        let origin = coord(v, upper);
        let mut step: [Point; 3] = from_fn(|k| ray(v, upper, k));
        for k in 0..3 {
            if (0..k).any(|a| !dot3_q(&step[a], &step[k]).is_zero()) {
                return Err("stock axes are not perpendicular");
            }
            let len = rational_sqrt(&dot3_q(&step[k], &step[k]))
                .filter(|x| x.is_positive())
                .ok_or("stock direction needs a rational unit vector")?;
            for x in &mut step[k] {
                *x *= &setback[k] / &len;
            }
        }
        let mut tiles: BTreeMap<&str, Tile> = BTreeMap::new();
        let mut limit: Point = from_fn(|_| Q::zero());
        let mut volume = Q::zero();
        for p in &body.parents {
            let t = Tile::read(p, &origin, &step)?;
            if tiles
                .values()
                .any(|u| (0..3).all(|k| t.lo[k] < u.hi[k] && u.lo[k] < t.hi[k]))
            {
                return Err("overlapping stock parents");
            }
            for k in 0..3 {
                limit[k] = limit[k].clone().max(t.hi[k].clone());
            }
            volume += (0..3).map(|k| &t.hi[k] - &t.lo[k]).product::<Q>();
            tiles.insert(&p.id, t);
        }
        if limit.iter().any(|x| x <= &Q::one()) || limit.iter().product::<Q>() != volume {
            return Err("incomplete stock or excess setback");
        }
        let mut s = Self {
            origin,
            step,
            limit,
            faces: BTreeMap::new(),
        };
        for f in &body.boundary_regions {
            s.label(&tiles[f.region.parent_id.as_str()], f)?;
        }
        if s.faces.len() != 6 {
            return Err("missing exterior stock ownership");
        }
        Ok(s)
    }

    fn label(&mut self, t: &Tile, f: &'a DesignBoundaryRegion) -> Result<()> {
        let (k, positive) = t.axes[f.region.axis];
        let high = f.region.upper == positive;
        if (high && t.hi[k] != self.limit[k]) || (!high && !t.lo[k].is_zero()) {
            return Err("internal face marked as stock exterior");
        }
        if let Some(old) = self.faces.insert((k, high), f) {
            if (old.feature.as_str(), &old.lineage, metadata(old))
                != (f.feature.as_str(), &f.lineage, metadata(f))
            {
                return Err("split design ownership on a stock plane");
            }
        }
        Ok(())
    }
    pub fn point(&self, p: &Point) -> [Q; 4] {
        from_fn(|k| {
            if k == 3 {
                Q::one()
            } else {
                &self.origin[k] + (0..3).map(|i| &self.step[i][k] * &p[i]).sum::<Q>()
            }
        })
    }
}

// The replacement quads need not be affine rectangles in the original
// chart. Do not copy its interval or parameter axis onto them.
pub(in crate::edge_ops) fn metadata(f: &DesignBoundaryRegion) -> Json {
    let mut m = f.metadata.clone();
    if let Json::Object(ref mut fields) = m {
        fields.remove("source_domain");
        fields.remove("source_parameter_axis");
    }
    m
}

// This frame describes the parameter box, never a world-space distance.
impl<'a> Stock<'a> {
    pub(super) fn chart(
        body: &'a WideNurbsBody,
        parent: &WideNurbsVolume,
        upper: [bool; 3],
        fractions: Point,
    ) -> Result<Self> {
        if fractions.iter().any(|f| f <= &Q::zero() || f >= &Q::one()) {
            return Err("junction fractions must lie strictly inside the parent");
        }
        let domain = parent
            .domain()
            .map_err(|_| "invalid source domain")?
            .map(|d| d.map(rational));
        let origin = from_fn(|k| domain[k][usize::from(upper[k])].clone());
        let step = from_fn(|k| {
            from_fn(|j| {
                if k == j {
                    (&domain[k][usize::from(!upper[k])] - &origin[k]) * &fractions[k]
                } else {
                    Q::zero()
                }
            })
        });
        let limit = fractions.map(|f| f.recip());
        let mut s = Self {
            origin,
            step,
            limit: limit.clone(),
            faces: BTreeMap::new(),
        };
        let full = Tile {
            lo: from_fn(|_| Q::zero()),
            hi: limit,
            axes: from_fn(|i| (i, !upper[i])),
        };
        for f in &body.boundary_regions {
            s.label(&full, f)?;
        }
        if s.faces.len() != 6 {
            return Err("incomplete chart boundary");
        }
        Ok(s)
    }
}
