//! Both sides of the same guide complex. Work on one chamber of an
//! oriented plane arrangement. The input may contain many original
//! parents. Every genuine support and its ownership must survive.
use super::*;
mod grid;
mod shell;
use crate::edge_layers::native::tangents;
use grid::Grid;

#[derive(Clone)]
struct Axis {
    cell: usize,
    start: Q,
    width: Q,
    side: Option<usize>,
    outer: Option<usize>,
    extent: Q,
}

fn next(i: usize, end: usize, n: usize) -> Option<usize> {
    if end == 0 {
        i.checked_sub(1)
    } else {
        (i + 2 < n).then_some(i + 1)
    }
}

fn bands(g: &Grid, j: usize, r: &Q) -> Result<Vec<Axis>> {
    let l = &g.levels[j];
    let i = g.shadow[j];
    let mut consumed = Set::from([i]);
    let mut bounds = [l[i].clone(), l[i + 1].clone()];
    let mut bands = vec![];
    for end in 0..2 {
        let outer = next(i, end, l.len());
        let solid = outer.is_some_and(|k| {
            let mut p = g.shadow;
            p[j] = k;
            g.solid(p)
        });
        if solid == g.inside {
            continue;
        }
        let width = if end == 1 { r.clone() } else { -r };
        let start = &bounds[end] - &width;
        let mut extent = Q::one();
        if let Some(k) = outer {
            consumed.insert(k);
            extent = (&l[k + end] - &start) / &width;
        }
        bounds[end] = start.clone();
        bands.push(Axis {
            cell: i,
            start,
            width,
            side: Some(end),
            outer,
            extent,
        });
    }
    if bounds[0] >= bounds[1] {
        return Err("overlapping contact stations");
    }
    let inner = |k, a: &Q, b: &Q| Axis {
        cell: k,
        start: a.clone(),
        width: b - a,
        side: None,
        outer: None,
        extent: Q::one(),
    };
    bands.push(inner(i, &bounds[0], &bounds[1]));
    for k in 0..l.len() - 1 {
        if !consumed.contains(&k) {
            bands.push(inner(k, &l[k], &l[k + 1]));
        }
    }
    Ok(bands)
}

struct Pattern {
    rails: Map<[usize; 2], (Edge, usize)>,
    diagonal: bool,
}

fn pattern(g: &Grid, s: &Stock, specs: &Map<Edge, (Q, Finish)>, budget: usize) -> Result<Pattern> {
    let labels = s.topology.supports(&s.view.turns)?;
    let mut sides = Map::new();
    let mut incident: Map<usize, Vec<Edge>> = Map::new();
    for &e in specs.keys() {
        if s.view.turns[&e]
            != if g.inside {
                Turn::Convex
            } else {
                Turn::Reentrant
            }
        {
            return Err("mixed incidence on one collar");
        }
        let faces = &s.topology.boundary[&e];
        sides.insert(e, [labels[&faces[0]], labels[&faces[1]]]);
        for v in e {
            incident.entry(v).or_default().push(e);
        }
    }
    let first = plan::choose(&incident, &sides, budget)?;
    let mut rails = Map::new();
    for (e, label) in first {
        let faces = &s.topology.boundary[&e];
        let k = usize::from(labels[&faces[0]] != label);
        let [a, b] = [faces[k], faces[1 - k]];
        let axes = [g.side(e, &s.normals[&a])?, g.side(e, &s.normals[&b])?];
        g.check_rail(e, 3 - axes[0] / 2 - axes[1] / 2)?;
        if rails.insert(axes, (e, s.view.regions[&a])).is_some() {
            return Err("duplicated chamber rail");
        }
    }
    let diagonal = incident.values().any(|e| e.len() == 2);
    Ok(Pattern { rails, diagonal })
}

fn frame(g: &Grid, p: &Pattern, d: [&Axis; 3]) -> Result<Frame> {
    let mut origin = from_fn(|_| Q::zero());
    let vector = from_fn(|i| {
        origin = add(&origin, &mul(&g.axes[i], &d[i].start));
        mul(&g.axes[i], &d[i].width)
    });
    let mut rails = vec![];
    for (&pair, &(edge, region)) in &p.rails {
        if pair.iter().all(|&a| d[a / 2].side == Some(a % 2)) {
            rails.push(Rail {
                axes: pair.map(|a| a / 2),
                edge,
                region,
            });
        }
    }
    let corner = if rails.len() == 3 {
        rails[0]
            .edge
            .into_iter()
            .find(|i| rails[1..].iter().all(|r| r.edge.contains(i)))
            .ok_or("lost joint")?
    } else {
        0
    };
    Ok(Frame {
        origin,
        vector,
        at: [[None; 2]; 3],
        sides: [[0; 4]; 6],
        corner,
        rails,
    })
}

fn fill(
    mesh: &mut Mesh,
    g: &Grid,
    pattern: &Pattern,
    d: [&Axis; 3],
    kind: Finish,
    budget: usize,
) -> Result<()> {
    let active = (0..3).filter(|&j| d[j].side.is_some()).collect::<Vec<_>>();
    let core = d.map(|a| a.cell);
    let inside = g.solid(core);
    let mut other = None;
    for mask in 1..1 << active.len() {
        let mut c = core.map(Some);
        for (i, &j) in active.iter().enumerate() {
            if mask & (1 << i) != 0 {
                c[j] = d[j].outer;
            }
        }
        let full = c.iter().all(Option::is_some) && g.solid(c.map(Option::unwrap));
        if other.replace(full).is_some_and(|b| b != full) {
            return Err("separate neighbouring chambers");
        }
    }
    let outside = other.unwrap_or(false);
    if !inside && !outside {
        return Ok(());
    }
    let f = frame(g, pattern, d)?;
    if !f.rails.is_empty() && inside != outside && (core != g.shadow || inside != g.inside) {
        return Err("unselected crease in shared collar");
    }
    if inside {
        let pieces = split::split(&active, &f.rails, pattern.diagonal, kind)?;
        for p in pieces {
            if mesh.cells.len() >= budget {
                return Err("chamber cell budget");
            }
            mesh.insert(&f, None, false, p, kind)?;
        }
    }
    if outside {
        let size = d.map(|a| a.extent.clone());
        for p in shell::pieces(&f, &active, &size, kind, g.inside)? {
            if mesh.cells.len() >= budget {
                return Err("chamber shell budget");
            }
            mesh.insert(&f, None, true, p, kind)?;
        }
    }
    Ok(())
}

pub(super) fn place(
    s: &Stock,
    source: &WideNurbsBody,
    specs: &Map<Edge, (Q, Finish)>,
    r: &Q,
    budget: usize,
) -> std::result::Result<FittedView, String> {
    let g = Grid::from(s, specs, budget)?;
    g.verify(s, source)?;
    let kind = specs.values().next().ok_or("empty signed collar")?.1;
    let pattern = pattern(&g, s, specs, budget)?;
    let cuts = [bands(&g, 0, r)?, bands(&g, 1, r)?, bands(&g, 2, r)?];
    let mut mesh = Mesh::default();
    for at in spline_tensor::coordinates(cuts.each_ref().map(Vec::len)) {
        fill(
            &mut mesh,
            &g,
            &pattern,
            from_fn(|k| &cuts[k][at[k]]),
            kind,
            budget,
        )?;
    }
    let topology = Complex::build(&mesh.cells)?;
    let points: Map<usize, &Point3> = mesh.ids.iter().map(|((_, q), &id)| (id, q)).collect();
    mesh.tags.retain(|f, _| topology.owners[f].len() == 1);
    for (&f, v) in &topology.owners {
        if v.len() != 1 || mesh.tags.contains_key(&f) {
            continue;
        }
        let i = g.region(topology.cycle[&f].map(|id| points[&id]))?;
        mesh.tags.insert(f, (i, None, None));
    }
    finish_mesh(mesh, source, specs)
}
