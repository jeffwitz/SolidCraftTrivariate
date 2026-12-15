//! Test-only common quadratic denominator on a selected layer component.
pub(crate) mod rail_network;
use super::*;
use std::{env, fs, path::PathBuf};

fn attach(_: &NurbsBody, s: &mut Space) -> Result<Vec<Ratio>> {
    let input = fs::read_to_string(env::var("SCT_LAYER").unwrap()).unwrap();
    let mut weights = vec![None; s.ndof];
    let mut directions = vec![None; s.cells.len()];
    for line in input.lines() {
        let values = line
            .split_whitespace()
            .map(|x| x.parse::<usize>().unwrap())
            .collect::<Vec<_>>();
        let [i, a, flip] = values[..] else {
            return Err("invalid layer row");
        };
        if a >= 3 || flip > 1 || i >= directions.len() || directions[i].replace((a, flip)).is_some()
        {
            return Err("invalid direction");
        }
    }
    for (c, dir) in s.cells.iter_mut().zip(directions) {
        if c.pole.is_some() {
            return Err("collapsed trace unsupported");
        }
        let mut local = [Ratio::one(); 27];
        for (i, &id) in c.dofs.iter().enumerate() {
            if let Some((a, flip)) = dir {
                let t = index(i)[a];
                let t = if flip == 1 { 2 - t } else { t };
                local[i] = Ratio::new(4 + (t * t) as i128, 4)?;
            }
            if weights[id]
                .replace(local[i])
                .is_some_and(|old| old != local[i])
            {
                return Err("incompatible denominator traces");
            }
        }
        c.shaft_weights = Some(Box::new(local));
    }
    install(s)?;
    rail_network::install(s)?;
    weights
        .into_iter()
        .collect::<Option<_>>()
        .ok_or("missing weights")
}

#[test]
#[ignore = "explicit experimental study directory"]
fn local_weight_solve() {
    let root = PathBuf::from(env::var("SCT_STUDY").unwrap());
    let read =
        |file: &str| crate::json::parse(&fs::read_to_string(root.join(file)).unwrap()).unwrap();
    let feature = read("feature.json");
    let job = read("job.json");
    let body = NativeFeature::from_json(&feature)
        .unwrap()
        .replayed_analysis_parents()
        .unwrap();
    if let Some(path) = env::var_os("SCT_PREPARE") {
        let plan = parse_refinement_plan(job.field("plan").unwrap()).unwrap();
        let space = space::build_space(&body, Some(plan.max_cells), 1).unwrap();
        let continuity = continuity::plan(&body, &space).unwrap();
        let zeros = vec![0.; space.ndof * 3];
        let cells = space
            .cells
            .iter()
            .map(|c| cell_output(c, &body, &zeros, true, false, 0., 0.).unwrap())
            .collect();
        let report = object([
            ("sampled_cells", Json::Array(cells)),
            (
                "c1_cell_pairs",
                Json::Array(continuity.pairs.into_iter().map(numbers).collect()),
            ),
        ]);
        use std::io::Write;
        write!(fs::File::create_new(path).unwrap(), "{report}").unwrap();
        return;
    }
    let mut result = run_geometry(
        None,
        &body,
        &job,
        Some(SingularQuadrature::Auto),
        false,
        1,
        true,
        None,
        |_, v| v,
        crate::tolerance::DESKTOP_RESIDUAL,
        Some(attach),
    )
    .unwrap();
    if let (Some(path), Json::Object(fields)) = (env::var_os("SCT_NETWORK"), &mut result) {
        fields.insert("field_basis".into(), text("experimental_rail_network"));
        fields.insert(
            "experimental_rail_rows".into(),
            text(&fs::read_to_string(path).unwrap()),
        );
    }
    let mut out = fs::File::create_new(env::var("SCT_OUTPUT").unwrap()).unwrap();
    use std::io::Write;
    write!(out, "{result}").unwrap();
}

/// Test-only signed coordinate frame (t, a, b), polynomial P and end taper.
pub(crate) struct Lifting {
    axes: [usize; 3],
    high: [bool; 3],
    coeff: [f64; 4],
    taper: i32,
}

impl Lifting {
    pub(crate) fn apply(&self, x: Vector, values: &mut [f64], grad: &mut [Vector]) {
        let sign = self.high.map(|h| if h { -1. } else { 1. });
        let [t, a, b] = std::array::from_fn(|i| {
            if self.high[i] {
                1. - x[self.axes[i]]
            } else {
                x[self.axes[i]]
            }
        });
        let [c, d, e, f] = self.coeff;
        let p = c + t * (d + t * (e + t * f));
        let dp = d + t * (2. * e + 3. * t * f);
        let (s, ds) = match self.taper {
            -1 => (t, 1.),
            1 => (1. - t, -1.),
            _ => (1., 0.),
        };
        let h = a * (1. - 2. * a) * (1. - a).powi(2);
        let dh = (1. - 4. * a) * (1. - a).powi(2) - 2. * a * (1. - 2. * a) * (1. - a);
        let m = (1. - b).powi(2);
        let l = [
            (1. - t) * (1. - 2. * t),
            4. * t * (1. - t),
            t * (2. * t - 1.),
        ];
        let dl = [4. * t - 3., 4. - 8. * t, 4. * t - 1.];
        for n in 0..27 {
            let at = index(n);
            let [i, j, k] = std::array::from_fn(|r| {
                if self.high[r] {
                    2 - at[self.axes[r]]
                } else {
                    at[self.axes[r]]
                }
            });
            // Inward derivatives at a=b=0. W=1+(1-b)^2.
            let da = if k == 0 { [-3., 4., -1.][j] } else { 0. };
            let db = if j == 0 { [-2., 2.5, -0.5][k] } else { 0. };
            let r = p * db - da;
            let y = s * l[i] * r;
            let dy = (ds * l[i] + s * dl[i]) * r + s * l[i] * dp * db;
            values[n] += h * m * y;
            for (j, v) in [h * m * dy, dh * m * y, -2. * h * (1. - b) * y]
                .into_iter()
                .enumerate()
            {
                grad[n][self.axes[j]] += sign[j] * v;
            }
        }
    }
}

fn install(s: &mut Space) -> Result<()> {
    let Some(path) = env::var_os("SCT_RAILS") else {
        return Ok(());
    };
    for line in fs::read_to_string(path).unwrap().lines() {
        let mut it = line.split_whitespace();
        let id = it.next().unwrap().parse::<usize>().unwrap();
        let c = &mut s.cells[id];
        let &[[(a, ha), (b, hb)]] = c.rails.as_slice() else {
            return Err("expected one simple rail");
        };
        let taper = it.next().unwrap().parse::<i32>().unwrap();
        let coeff = std::array::from_fn(|_| it.next().unwrap().parse::<f64>().unwrap());
        if !matches!(taper, -1..=1)
            || !coeff.iter().all(|v| v.is_finite())
            || it.next().is_some()
            || c.lifting.is_some()
        {
            return Err("invalid lift");
        }
        for (i, w) in c.shaft_weights.as_ref().unwrap().iter().enumerate() {
            let k = index(i)[b];
            let j = if hb { k } else { 2 - k };
            if *w != Ratio::new((4 + j * j) as i128, 4)? {
                return Err("incompatible lift denominator");
            }
        }
        c.lifting = Some(Lifting {
            axes: [3 - a - b, a, b],
            high: [false, ha, hb],
            coeff,
            taper,
        });
    }
    Ok(())
}

type Cuts = BTreeMap<usize, [usize; 3]>;
pub(super) fn split_plan() -> Result<Cuts> {
    let mut cuts = Cuts::new();
    if let Some(path) = env::var_os("SCT_TRACE_CUTS") {
        for line in fs::read_to_string(path)
            .map_err(|_| "missing cut plan")?
            .lines()
        {
            let v = line
                .split_whitespace()
                .map(|x| x.parse::<usize>().map_err(|_| "invalid cut count"))
                .collect::<Result<Vec<_>>>()?;
            let [id, a, b, c] = v[..] else {
                return Err("invalid trace cut plan");
            };
            if cuts.insert(id, [a, b, c]).is_some() {
                return Err("duplicate trace cut");
            }
        }
    }
    Ok(cuts)
}
pub(super) fn split_bounds(
    cuts: &Cuts,
    id: usize,
    bounds: [[Ratio; 2]; 3],
    rails: &[[(usize, bool); 2]],
) -> Result<Vec<[[Ratio; 2]; 3]>> {
    let Some(&steps) = cuts.get(&id) else {
        return Ok(vec![bounds]);
    };
    if !rails.is_empty() || steps.iter().any(|&v| !(1..=32).contains(&v)) {
        return Err("unsupported trace cuts");
    }
    let mut out = vec![];
    for at in crate::exact::spline_tensor::coordinates(steps) {
        let mut child = bounds;
        for a in 0..3 {
            let [lo, hi] = bounds[a];
            for j in 0..2 {
                child[a][j] = lo.checked_add(
                    hi.checked_sub(lo)?
                        .checked_mul(Ratio::new((at[a] + j) as i128, steps[a] as i128)?)?,
                )?;
            }
        }
        out.push(child);
    }
    Ok(out)
}
