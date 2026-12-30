mod edges;
mod footprint;
mod ridges;
mod weights;
use super::*;
use solidcraft_trivariate::nurbs_volume::WideNurbsVolume;

// Estimate the extent along a parameter from the longest control polygon.
// This is a mesh size heuristic, independent of the global coordinate frame.
fn divisions(p: &WideNurbsVolume, axis: usize, h: f64) -> Result<usize> {
    let mut shape = p.shape;
    shape[axis] = 1;
    let mut longest = 0_f64;
    for mut pos in coordinates(shape) {
        let mut length = 0.;
        let mut prev = None;
        for i in 0..p.shape[axis] {
            pos[axis] = i;
            let v = p.controls[index(p.shape, pos)];
            let x: [Q; 3] = std::array::from_fn(|j| int(v[j]) / int(v[3]));
            if let Some(y) = prev {
                let y: [Q; 3] = y;
                let d = std::array::from_fn(|j| real(&(&x[j] - &y[j])));
                length += dot(d, d).sqrt();
            }
            prev = Some(x);
        }
        longest = longest.max(length);
    }
    let n = (longest / h).ceil() as usize;
    if !(1..=128).contains(&n) {
        return Err("invalid or excessive divisions".into());
    }
    Ok(n)
}

type Marks = [BTreeSet<Q>; 3];

// Ignore a complete, internal record boundary of one selected sheet.
fn perimeter(
    body: &WideNurbsBody,
    sheet: &BTreeSet<usize>,
    r: &BoundaryRegion,
    i: usize,
    end: usize,
) -> bool {
    let [lo, hi] = r.domain[1 - i].map(q);
    let mut covered = int(0);
    for &j in sheet {
        let f = &body.boundary_regions[j].region;
        if f.axis == r.axis
            && f.upper == r.upper
            && f.parent_id == r.parent_id
            && f.domain[i][1 - end] == r.domain[i][end]
        {
            let [a, b] = f.domain[1 - i].map(q);
            covered += (hi.clone().min(b) - lo.clone().max(a)).max(int(0));
        }
    }
    covered < hi - lo
}

// A load-free contact and a support can occupy adjacent portions of
// the very same parent side. Require a common line, never a point.
fn shares_edge(r: &BoundaryRegion, here: &BoundaryRegion) -> bool {
    if here.parent_id != r.parent_id {
        return false;
    }
    if here.axis == r.axis {
        return here.upper == r.upper
            && (0..2).any(|axis| {
                let [a, b] = r.domain[axis];
                let [c, d] = here.domain[axis];
                let [l, h] = r.domain[1 - axis].map(q);
                let [u, v] = here.domain[1 - axis].map(q);
                (a == d || b == c) && l < v && u < h
            });
    }
    let u = usize::from(tangent_axes(r.axis)[1] == here.axis);
    let v = usize::from(tangent_axes(here.axis)[1] == r.axis);
    let [a, b] = r.domain[1 - u].map(q);
    let [c, d] = here.domain[1 - v].map(q);
    a < d
        && c < b
        && q(r.domain[u][here.upper as usize]) == int(here.upper as i128)
        && q(here.domain[v][r.upper as usize]) == int(r.upper as i128)
}

fn support(body: &WideNurbsBody, p: &Study, values: &[Prescription]) -> BTreeMap<String, Marks> {
    let mut marks: BTreeMap<String, Marks> = BTreeMap::new();
    for (i, value) in values.iter().enumerate() {
        if values[..i].contains(value) {
            continue;
        }
        let sheet = p
            .fixed
            .iter()
            .zip(values)
            .filter(|(_, other)| *other == value)
            .flat_map(|(group, _)| group.iter().copied())
            .collect();
        mark_sheet(body, &sheet, &mut marks);
    }
    marks
}

// Follow an actual boundary condition through all its records. A
// continuation inside the same Cartesian sheet is not a physical edge.
// Across any other edge include the neighbours' inward directions.
fn mark_sheet(body: &WideNurbsBody, sheet: &BTreeSet<usize>, marks: &mut Lines) {
    for &i in sheet {
        let r = &body.boundary_regions[i].region;
        let m = marks.entry(r.parent_id.clone()).or_default();
        m[r.axis].insert(int(r.upper as i128));
        for (j, a) in tangent_axes(r.axis).into_iter().enumerate() {
            for end in 0..2 {
                if perimeter(body, sheet, r, j, end) && !edges::internal(body, sheet, r, j, end) {
                    m[a].insert(q(r.domain[j][end]));
                }
            }
        }
        // At an edge of the sheet continue into the adjoining free
        // parent in its own normal direction, even on a reversed chart.
        for j in &body.interfaces {
            for (here, there) in [(&j.first, &j.second), (&j.second, &j.first)] {
                if shares_edge(r, here) {
                    if r.axis != here.axis {
                        let along = usize::from(tangent_axes(r.axis)[1] == here.axis);
                        if edges::internal(body, sheet, r, along, here.upper as usize) {
                            continue;
                        }
                    }
                    marks.entry(there.parent_id.clone()).or_default()[there.axis]
                        .insert(int(there.upper as i128));
                }
            }
        }
    }
}

fn axis_plan(
    v: &WideNurbsVolume,
    a: usize,
    m: &BTreeSet<Q>,
    loaded: Option<&BTreeSet<Q>>,
    depth: usize,
    n: usize,
) -> Result<(BTreeMap<Q, usize>, BTreeSet<Q>)> {
    let mut target: BTreeMap<Q, usize> = stations(&[int(0), int(1)], n)
        .into_iter()
        .map(|t| (t, 1))
        .collect();
    let mut focus = m.clone();
    let (grade, ratio) = if let Some(extra) = loaded {
        focus.extend(extra.iter().cloned());
        (extra, 2_i128)
    } else {
        (m, 4_i128)
    };
    for x in &focus {
        target.insert(x.clone(), v.degrees[a].max(MIN_DEGREE));
    }
    let mut breaks: BTreeSet<_> = target.keys().cloned().collect();
    breaks.extend(v.knots[a].iter().copied().map(q));
    if breaks.first() != Some(&int(0))
        || breaks.last() != Some(&int(1))
        || q(v.knots[a][0]) != int(0)
        || q(*v.knots[a].last().unwrap()) != int(1)
    {
        return Err("expected unit parent domains".into());
    }
    let xs = Vec::from_iter(breaks);
    for w in xs.windows(2) {
        for j in 0..2 {
            if grade.contains(&w[j]) {
                for l in 1..=depth {
                    let station = &w[j] + (&w[1 - j] - &w[j]) / int(ratio.pow(l as u32));
                    focus.insert(station.clone());
                    target.insert(station, 1);
                }
            }
        }
    }
    target.remove(&int(0));
    target.remove(&int(1));
    Ok((target, focus))
}

pub(super) fn patch(v: &WideNurbsVolume, plan: &Plan, offset: usize) -> Result<Patch> {
    let degrees = v.degrees.map(|d| d.max(MIN_DEGREE));
    if degrees.iter().any(|d| *d > MAX_DEGREE) {
        return Err("unsupported analysis degree".into());
    }
    let mut shape = v.shape;
    let mut controls: Vec<_> = v.controls.iter().map(|h| h.map(int)).collect();
    let mut knots: [Vec<Q>; 3] = std::array::from_fn(|_| vec![]);
    for a in 0..3 {
        let k: Vec<_> = v.knots[a].iter().copied().map(q).collect();
        let target = &plan[a];
        (shape, controls) = map_axis(shape, &controls, a, |line| {
            let (mut t, mut net) = spline::elevate(v.degrees[a], &k, line, degrees[a])?;
            for (x, &mult) in target {
                for _ in t.iter().filter(|y| *y == x).count()..mult {
                    (t, net) = spline::insert_once(degrees[a], &t, &net, x)?;
                }
            }
            knots[a] = t;
            Ok(net)
        })
        .map_err(|e| format!("parent refinement: {e:?}"))?;
    }
    if controls.iter().any(|h| h[3] <= int(0)) {
        return Err("invalid elevated weights".into());
    }
    Ok(Patch {
        degrees,
        offset,
        knots,
        shape,
        controls,
    })
}

pub(super) fn build(
    body: &WideNurbsBody,
    p: &Study,
    values: &[Prescription],
    target: Grading,
    automatic: bool,
) -> Result<(Space, f64, bool)> {
    let mut spacing = p.spacing;
    let plans = loop {
        let (plans, finer) = align(body, p, values, target, spacing)?;
        let [estimate, interior] = footprint::estimate(body, &plans);
        if automatic && finer && estimate >= MAX_TRIPLETS as u128 {
            spacing *= 2.;
            if !spacing.is_finite() {
                return Err("invalid automatic spline spacing".into());
            }
            continue;
        }
        if interior >= MAX_TRIPLETS as u128 {
            return Err(format!("native spline interior needs at least {interior} stiffness blocks (budget {MAX_TRIPLETS}); increase spacing or reduce grading").into());
        }
        break plans;
    };
    let mut space = Space {
        patches: vec![],
        ids: BTreeMap::new(),
        count: 0,
    };
    for v in &body.parents {
        let a = patch(v, &plans[&v.id], space.count)?;
        space.count += a.controls.len();
        if space.count > MAX_TRIPLETS / 8 {
            return Err("parent space budget".into());
        }
        space.ids.insert(v.id.clone(), space.patches.len());
        space.patches.push(a);
    }
    // Compare the final plans after transfer, multiplicity and weight enrichment.
    // An edge coinciding with an existing support need not add a single knot.
    let unchanged = matches!(target, Grading::Supports { shoulders: true })
        && plans
            == align(
                body,
                p,
                values,
                Grading::Supports { shoulders: false },
                spacing,
            )?
            .0;
    Ok((space, spacing, unchanged))
}

type Plan = [BTreeMap<Q, usize>; 3];

// Each transfer reads an immutable frontier. Every ordinary station
// travels one interface. Only selected boundaries and their grading
// travel a second interface, even if a coincident knot already existed.
type Lines = BTreeMap<String, Marks>;
fn transfer(body: &WideNurbsBody, seed: &Lines) -> Lines {
    let mut lines: Lines = seed
        .keys()
        .map(|id| (id.clone(), Marks::default()))
        .collect();
    for j in &body.interfaces {
        for i in 0..2 {
            let l = source_tangent(j.orientation, i);
            let u = tangent_axes(j.first.axis)[i];
            let v = tangent_axes(j.second.axis)[l];
            let x = j.first.domain[i].map(q);
            let mut y = j.second.domain[l].map(q);
            if reversed(j.orientation, i) {
                y.reverse()
            }
            let a = &j.first.parent_id;
            let b = &j.second.parent_id;
            for (from, to, k, r, s, t) in [(a, b, u, v, &x, &y), (b, a, v, u, &y, &x)] {
                let target = &mut lines.get_mut(to).unwrap()[r];
                for z in &seed[from][k] {
                    let c = local(s, z);
                    if c >= int(0) && c <= int(1) {
                        target.insert(mix(t, &c));
                    }
                }
            }
        }
    }
    lines
}

fn align(
    body: &WideNurbsBody,
    p: &Study,
    values: &[Prescription],
    target: Grading,
    spacing: f64,
) -> Result<(BTreeMap<String, Plan>, bool)> {
    let mut finer = false;
    let mut marks = support(body, p, values);
    let loaded = match target {
        Grading::Supports { shoulders } => {
            if shoulders {
                edges::shoulders(body, &mut marks);
                ridges::mark(body, &mut marks)?;
            }
            None
        }
        Grading::SurfaceLoads => {
            let mut selected = Lines::new();
            for (sheet, _) in &p.loads {
                mark_sheet(body, sheet, &mut selected);
            }
            Some(selected)
        }
    };
    let mut selected = Lines::new();
    let mut all = Lines::new();
    let mut plans = BTreeMap::new();
    for v in &body.parents {
        let empty = Marks::default();
        let m = marks.get(&v.id).unwrap_or(&empty);
        let graded = loaded
            .as_ref()
            .map(|lines| lines.get(&v.id).unwrap_or(&empty));
        let mut plan = Plan::default();
        let mut focus = Marks::default();
        for a in 0..3 {
            let n = divisions(v, a, spacing)?;
            finer |= n > 1;
            (plan[a], focus[a]) = axis_plan(v, a, &m[a], graded.map(|l| &l[a]), p.depth, n)?;
            for x in v.knots[a].iter().copied().map(q) {
                plan[a].entry(x).or_insert(1);
            }
        }
        selected.insert(v.id.clone(), focus);
        all.insert(
            v.id.clone(),
            std::array::from_fn(|a| plan[a].keys().cloned().collect()),
        );
        plans.insert(v.id.clone(), plan);
    }
    let near = transfer(body, &all);
    let far = transfer(body, &transfer(body, &selected));
    for (id, plan) in &mut plans {
        for a in 0..3 {
            for x in near[id][a].union(&far[id][a]) {
                plan[a].entry(x.clone()).or_insert(1);
            }
        }
    }
    for plan in plans.values_mut() {
        for axis in plan {
            axis.remove(&int(0));
            axis.remove(&int(1));
            if axis.len() > 128 {
                return Err("interface knot budget".into());
            }
        }
    }
    weights::enrich(body, &mut plans)?;
    Ok((plans, finer))
}
