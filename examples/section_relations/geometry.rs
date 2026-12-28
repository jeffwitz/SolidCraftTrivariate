//! Bounded integer sites in twelfths of a millimetre. Every allowed
//! subdivision and every extrusion lives on this same grid.
use super::*;
use solidcraft_trivariate::{
    exact::{bezier::Q, planar, vector::cross3_i128},
    tolerance::SHARED_MAX_KAPPA,
};

pub type V = [i64; 2];
pub type Quad = [V; 4];
pub const GRID: i64 = 12;

pub struct Scene {
    pub stock: Vec<V>,
    pub cuts: Vec<Vec<V>>,
    pub ids: Vec<String>,
    pub height: i64,
}

pub fn edges(p: &[V]) -> impl Iterator<Item = (V, V)> + '_ {
    p.iter().copied().zip(p.iter().copied().cycle().skip(1))
}

pub fn sub(a: V, b: V) -> V {
    [a[0] - b[0], a[1] - b[1]]
}

pub fn dot(a: V, b: V) -> i128 {
    (0..2).map(|k| i128::from(a[k]) * i128::from(b[k])).sum()
}

pub fn turn(a: V, b: V, c: V) -> i128 {
    let diff = |[x, y]: V| [i128::from(x), i128::from(y), 0];
    cross3_i128(diff(sub(b, a)), diff(sub(c, a))).expect("bounded sites")[2]
}

pub fn area2(p: &[V]) -> i128 {
    edges(p).map(|(a, b)| turn([0, 0], a, b)).sum()
}

pub fn convex(p: &[V]) -> bool {
    (0..p.len()).all(|i| turn(p[i], p[(i + 1) % p.len()], p[(i + 2) % p.len()]) > 0)
}

pub fn pt(p: V) -> planar::Point {
    p.map(|x| Q::from_integer(x.into()))
}

fn touches(a: V, b: V, c: V, d: V) -> bool {
    // Cheap exclusion before arbitrary-precision segment predicates.
    (0..2).all(|k| a[k].min(b[k]) <= c[k].max(d[k]) && c[k].min(d[k]) <= a[k].max(b[k]))
        && planar::segments_intersect(&pt(a), &pt(b), &pt(c), &pt(d))
}

pub fn contact(p: &[V], q: &[V]) -> bool {
    edges(p).any(|(a, b)| edges(q).any(|(c, d)| touches(a, b, c, d)))
}

// Only called after excluding boundary contact.
pub fn inside(p: &[V], x: V) -> bool {
    edges(p)
        .filter(|&(a, b)| (a[1] > x[1]) != (b[1] > x[1]) && (turn(a, b, x) > 0) == (b[1] > a[1]))
        .count()
        % 2
        == 1
}

fn point(j: &Json) -> Result<V> {
    let [a, b] = j.items()? else {
        return Err("expected point");
    };
    let p = [a.number::<i64>()?, b.number()?];
    if p.iter().any(|x| !(-1024..=1024).contains(x)) {
        return Err("coordinate outside experiment");
    }
    Ok(p.map(|x| x * GRID))
}

fn polygon(j: &Json, limit: usize, ids: &mut Vec<String>) -> Result<Vec<V>> {
    let id = j.field("id")?.text()?;
    if id.is_empty()
        || id.len() > 48
        || !id
            .bytes()
            .all(|c| c.is_ascii_alphanumeric() || matches!(c, b'-' | b'_'))
        || ids.iter().any(|s| s == id)
    {
        return Err("invalid or duplicate loop id");
    }
    ids.push(id.into());
    let p = j
        .field("vertices")?
        .items()?
        .iter()
        .map(point)
        .collect::<Result<Vec<_>>>()?;
    let n = p.len();
    if !(3..=limit).contains(&n) || area2(&p) <= 0 {
        return Err("expected bounded CCW loop");
    }
    for (i, (a, b)) in edges(&p).enumerate() {
        if turn(a, b, p[(i + 2) % n]) == 0
            || edges(&p)
                .enumerate()
                .any(|(k, (c, d))| k > i + 1 && !(i == 0 && k == n - 1) && touches(a, b, c, d))
        {
            return Err("non-simple or straight vertex");
        }
    }
    Ok(p)
}

impl Scene {
    pub fn parse(j: &Json) -> Result<Self> {
        let mut keys = vec!["family", "height_mm", "outer", "cuts"];
        if let Ok(v) = j.field("top_shift_mm") {
            if point(v)? != [0, 0] {
                return Err("not vertical");
            }
            keys.push("top_shift_mm");
        }
        if let Ok(v) = j.field("construction") {
            if !v.items()?.is_empty() {
                return Err("explicit guides");
            }
            keys.push("construction");
        }
        j.keys(&keys)?;
        let h = j.field("height_mm")?.number::<i64>()?;
        let loops = j.field("cuts")?.items()?;
        if j.field("family")?.text()? != "sketch_layer_partition_v1"
            || !(1..=1024).contains(&h)
            || !(2..=4).contains(&loops.len())
        {
            return Err("outside section experiment");
        }
        let mut ids = Vec::new();
        let outer = j.field("outer")?;
        outer.keys(&["id", "vertices"])?;
        let stock = polygon(outer, 8, &mut ids)?;
        let mut cuts: Vec<Vec<V>> = Vec::new();
        for l in loops {
            l.keys(&["id", "vertices", "z_interval_mm"])?;
            if point(l.field("z_interval_mm")?)? != [0, h * GRID] {
                return Err("expected through cuts");
            }
            let p = polygon(l, 4, &mut ids)?;
            if !convex(&p)
                || contact(&p, &stock)
                || !inside(&stock, p[0])
                || cuts
                    .iter()
                    .any(|q| contact(&p, q) || inside(q, p[0]) || inside(&p, q[0]))
            {
                return Err("expected strictly convex separated internal cuts");
            }
            cuts.push(p);
        }
        Ok(Self {
            stock,
            cuts,
            ids,
            height: h * GRID,
        })
    }
}

// For a bilinear section A is affine, as is det A = d. The three
// relevant corner maxima are ||A||_F²/d, ||A||₂/h and h ||A||₂/d.
// A convex numerator divided by a positive affine denominator cannot
// exceed its largest vertex ratio. Test the spectral bound without roots.
pub fn quality(q: &Quad, h: i64) -> Option<usize> {
    let h2 = i128::from(h).pow(2);
    let mut ceiling = 1;
    for i in 0..4 {
        let (p, a, b) = (q[i], q[(i + 1) % 4], q[(i + 3) % 4]);
        let d = turn(p, a, b);
        if d <= 0 {
            return None;
        }
        let (u, v) = (sub(a, p), sub(b, p));
        let s = dot(u, u) + dot(v, v);
        // Largest squared singular value <= n/m. Short circuit n>=s*m:
        // remaining products are at most (s*h²)² < 2^118 on this grid.
        let upper =
            |n: i128, m: i128| n >= s * m || (2 * n >= s * m && n * (s * m - n) <= d * d * m * m);
        let passes = |k: usize| {
            let k = k as i128;
            s * k <= d * (k * k + 1) && upper(k * k * h2, 1) && upper(d * d * k * k, h2)
        };
        if !passes(SHARED_MAX_KAPPA) {
            return None;
        }
        let mut high = SHARED_MAX_KAPPA;
        while ceiling < high {
            let mid = (ceiling + high) / 2;
            if passes(mid) {
                high = mid
            } else {
                ceiling = mid + 1
            }
        }
    }
    Some(ceiling)
}
