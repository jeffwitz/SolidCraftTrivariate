//! Offline local height closure of native, affine-z column bodies.
//! The audit is a trace-grid screen only, never solver admission.
#[path = "../tests/references/column_weights.rs"]
#[allow(dead_code)]
mod weights;
use num_traits::{One, ToPrimitive, Zero};
use solidcraft_trivariate::{
    constraint_system::Ratio, exact::bezier::Q, json::parse, nurbs_body::NurbsBody,
    nurbs_interface::BoundaryRegion, nurbs_volume::NurbsVolume,
};
use std::collections::{BTreeMap, BTreeSet};
type Result<T> = std::result::Result<T, String>;
fn q(k: Ratio) -> Q {
    Q::new(k.numerator().into(), k.denominator().into())
}
fn ratio(v: &Q) -> Result<Ratio> {
    Ratio::new(
        v.numer().to_i128().ok_or("height numerator overflow")?,
        v.denom().to_i128().ok_or("height denominator overflow")?,
    )
    .map_err(str::to_string)
}
struct Layer {
    base: Q,
    height: Q,
    marks: BTreeSet<Q>,
}
impl Layer {
    fn new(p: &NurbsVolume) -> Result<Self> {
        if p.degrees[2] != 1 || p.degrees.iter().any(|d| *d > 2) {
            return Err("expected at most quadratic planar degrees and linear height".into());
        }
        let z = |h: &[i64; 4]| Q::new(h[2].into(), h[3].into());
        let n = p.shape[2];
        let base = z(&p.controls[0]);
        let height = z(&p.controls[n - 1]) - &base;
        let ts = p.knots[2][1..=n].iter().copied().map(q).collect::<Vec<_>>();
        if height <= Q::zero()
            || !ts[0].is_zero()
            || !ts[n - 1].is_one()
            || ts.windows(2).any(|w| w[0] >= w[1])
        {
            return Err("expected positive normalized height".into());
        }
        let heights = ts.iter().map(|t| &base + t * &height).collect::<Vec<_>>();
        for row in p.controls.chunks_exact(n) {
            for (h, v) in row.iter().zip(&heights) {
                if [0, 1, 3].iter().any(|&i| h[i] != row[0][i]) || z(h) != *v {
                    return Err("not an affine extrusion".into());
                }
            }
        }
        Ok(Self {
            base,
            height,
            marks: heights.into_iter().collect(),
        })
    }
    fn interval(&self, r: &BoundaryRegion) -> [Q; 2] {
        r.domain[1].map(|t| &self.base + q(t) * &self.height)
    }
}
pub fn close(body: &NurbsBody) -> Result<NurbsBody> {
    body.validate_structure()?;
    let ids: BTreeMap<_, _> = body
        .parents
        .iter()
        .enumerate()
        .map(|(i, p)| (p.id.as_str(), i))
        .collect();
    let mut layers = body
        .parents
        .iter()
        .map(Layer::new)
        .collect::<Result<Vec<_>>>()?;
    let mut pairs = Vec::new();
    for f in &body.interfaces {
        if f.first.axis >= 2
            || f.second.axis >= 2
            || f.orientation.swap
            || f.orientation.flip_second
        {
            return Err("expected parallel vertical walls".into());
        }
        let a = ids[f.first.parent_id.as_str()];
        let b = ids[f.second.parent_id.as_str()];
        let z = layers[a].interval(&f.first);
        if z != layers[b].interval(&f.second) {
            return Err("height mismatch".into());
        }
        // Height insertion cannot repair a denominator mismatch or
        // change the direction in which the contour spaces are nested.
        if !weights::proportional(body, f) {
            continue;
        }
        let x = grid(&body.parents[a], &f.first, 0, false);
        let y = grid(&body.parents[b], &f.second, 0, f.orientation.flip_first);
        let mut targets = Vec::new();
        if finer(&x, &y) {
            targets.push(a)
        }
        if finer(&y, &x) {
            targets.push(b)
        }
        if !targets.is_empty() {
            pairs.push((a, b, z, targets));
        }
    }
    // Finite closure. Each new mark belongs to the original physical
    // levels or region ends. Only a wall containing the mark transmits it.
    loop {
        let mut changed = false;
        for (a, b, [lo, hi], targets) in &pairs {
            let levels: BTreeSet<_> = layers[*a]
                .marks
                .union(&layers[*b].marks)
                .filter(|v| lo <= *v && *v <= hi)
                .cloned()
                .chain([lo.clone(), hi.clone()])
                .collect();
            // If either side can be finer, minimize new knots here.
            // Revisit this choice whenever another wall adds a mark.
            let i = *targets
                .iter()
                .min_by_key(|&&i| levels.difference(&layers[i].marks).count())
                .unwrap();
            let n = layers[i].marks.len();
            layers[i].marks.extend(levels);
            changed |= layers[i].marks.len() != n;
        }
        if !changed {
            break;
        }
    }
    let mut out = body.clone();
    for (p, l) in out.parents.iter_mut().zip(layers) {
        for h in l.marks {
            let t = ratio(&((h - &l.base) / &l.height))?;
            if !p.knots[2].contains(&t) {
                *p = p
                    .insert_knot(2, t, 1)
                    .map_err(|e| format!("{} height insertion: {e:?}", p.id))?;
            }
        }
    }
    out.validate_structure()?;
    out.validate_interface_orientation()?;
    if screen(&out)?.blocked != out.interfaces.len() - pairs.len() {
        return Err("unresolved height closure".into());
    }
    Ok(out)
}

// Map the trace knots to the common oriented region. Degree elevation
// to Q2 preserves continuity, hence raises interior multiplicities.
fn grid(p: &NurbsVolume, r: &BoundaryRegion, d: usize, flip: bool) -> BTreeMap<Q, usize> {
    let axis = if d == 0 { 1 - r.axis } else { 2 };
    let [a, b] = r.domain[d].map(q);
    let mut out = BTreeMap::new();
    for &k in &p.knots[axis] {
        let t = (q(k) - &a) / (&b - &a);
        if t >= Q::zero() && t <= Q::one() {
            let u = if flip { Q::one() - t } else { t };
            *out.entry(u).or_insert(2 - p.degrees[axis]) += 1;
        }
    }
    out
}
fn finer(fine: &BTreeMap<Q, usize>, coarse: &BTreeMap<Q, usize>) -> bool {
    fine.contains_key(&Q::zero())
        && fine.contains_key(&Q::one())
        && coarse
            .iter()
            .all(|(k, m)| k.is_zero() || k.is_one() || fine.get(k).is_some_and(|n| n >= m))
}
#[derive(Debug, Default, PartialEq)]
pub struct Screen {
    pub spans: usize,
    pub walls: usize,
    pub weights_failed: usize,
    pub height_failed: usize,
    pub contour_failed: usize,
    pub opposite_directions: usize,
    pub between_columns: usize,
    pub blocked_between: usize,
    pub blocked: usize,
}
pub fn screen(body: &NurbsBody) -> Result<Screen> {
    let mut s = Screen {
        spans: body.validate_structure()?.spans,
        ..Default::default()
    };
    let parents: BTreeMap<_, _> = body.parents.iter().map(|p| (&p.id, p)).collect();
    for p in &body.parents {
        Layer::new(p)?;
    }
    for f in &body.interfaces {
        if f.first.axis >= 2
            || f.second.axis >= 2
            || f.orientation.swap
            || f.orientation.flip_second
        {
            return Err("expected parallel vertical walls".into());
        }
        let (a, b) = (&f.first, &f.second);
        let mut ok = [true; 2];
        let mut independently_nested = true;
        for d in 0..2 {
            let x = grid(parents[&a.parent_id], a, d, false);
            let y = grid(
                parents[&b.parent_id],
                b,
                d,
                d == 0 && f.orientation.flip_first,
            );
            let sides = [finer(&x, &y), finer(&y, &x)];
            for i in 0..2 {
                ok[i] &= sides[i]
            }
            if !sides[0] && !sides[1] {
                independently_nested = false;
                if d == 0 {
                    s.contour_failed += 1
                } else {
                    s.height_failed += 1
                }
            }
        }
        let weights = weights::proportional(body, f);
        s.weights_failed += usize::from(!weights);
        s.walls += 1;
        let nested = ok[0] || ok[1];
        s.opposite_directions += usize::from(independently_nested && !nested);
        let blocked = usize::from(!weights || !nested);
        s.blocked += blocked;
        if a.parent_id.split('/').next() != b.parent_id.split('/').next() {
            s.between_columns += 1;
            s.blocked_between += blocked;
        }
    }
    Ok(s)
}
fn main() -> Result<()> {
    let mut args = std::env::args().skip(1);
    let path = args.next().ok_or("expected input.body.json")?;
    let out = args.next().ok_or("expected new output path")?;
    let data = std::fs::read_to_string(path).map_err(|e| e.to_string())?;
    let body = NurbsBody::from_json(&parse(&data)?).map_err(|e| format!("{e:?}"))?;
    let before = screen(&body)?;
    let result = close(&body)?;
    let after = screen(&result)?;
    println!("before {before:?}\nafter  {after:?}");
    use std::io::Write;
    std::fs::File::create_new(out)
        .and_then(|mut f| f.write_all(result.to_json().to_string().as_bytes()))
        .map_err(|e| e.to_string())
}
