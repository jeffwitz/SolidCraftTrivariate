use super::*;

/// A support sheet must continue through both smooth seams and inward
/// creases. Reachability gives the unique least closed cover of the seeds.
pub(super) fn outer(
    m: &Complex,
    turns: &Map<Edge, Turn>,
    label: &Map<Face, Face>,
    sites: &Map<Edge, Site>,
) -> Map<Face, usize> {
    let mut todo = vec![];
    for (e, site) in sites {
        if site.cells == 1
            || (turns[e] == Turn::Reentrant && site.land.is_some() && site.cells != 2)
        {
            todo.extend(m.boundary[e].iter().map(|q| label[q]));
        }
    }
    cover(m, turns, label, todo)
}

pub(super) fn cover(
    m: &Complex,
    turns: &Map<Edge, Turn>,
    label: &Map<Face, Face>,
    mut todo: Vec<Face>,
) -> Map<Face, usize> {
    let mut next = Map::<Face, Set<Face>>::new();
    for (e, pair) in &m.boundary {
        if turns[e] == Turn::Reentrant {
            let [a, b] = [0, 1].map(|i| label[&pair[i]]);
            next.entry(a).or_default().insert(b);
            next.entry(b).or_default().insert(a);
        }
    }
    let mut cover = Set::new();
    while let Some(f) = todo.pop() {
        if cover.insert(f) {
            if let Some(neighbors) = next.get(&f) {
                todo.extend(neighbors);
            }
        }
    }
    label
        .iter()
        .filter(|(_, l)| cover.contains(*l))
        .map(|(&f, _)| (f, m.owners[&f][0]))
        .collect()
}

/// Unit capacities on the cell dual. All single-quad caps constrain the
/// same cut. A cap owner stays inside and every other incident cell stays
/// outside. The residual source component is the least minimum cut.
pub(super) fn interior(m: &Complex, n: usize, caps: &[(usize, usize)]) -> Result<Map<Face, usize>> {
    let mut inside = Set::new();
    let mut outside = Set::new();
    for &(v, owner) in caps {
        inside.insert(owner);
        let star = &m.vertex_cells[&v];
        if star.len() < 2 {
            return Err("no interior exit for a cap");
        }
        outside.extend(star.iter().copied().filter(|&c| c != owner));
    }
    if !inside.is_disjoint(&outside) {
        return Err("conflicting end caps");
    }
    let mut residual = vec![Map::new(); n + 2];
    let (source, sink) = (n, n + 1);
    let mut arc = |a: usize, b: usize, w: usize| {
        *residual[a].entry(b).or_insert(0usize) += w;
        residual[b].entry(a).or_default();
    };
    for owners in m.owners.values() {
        if let &[a, b] = owners.as_slice() {
            arc(a, b, 1);
            arc(b, a, 1);
        }
    }
    let fixed = m.owners.len() + 1;
    for i in inside {
        arc(source, i, fixed);
    }
    for i in outside {
        arc(i, sink, fixed);
    }
    let reachable = minimum_cut(residual, source, sink);
    let mut sheet = Map::new();
    for (&q, owners) in &m.owners {
        if let &[a, b] = owners.as_slice() {
            if reachable[a] != reachable[b] {
                sheet.insert(q, if reachable[a] { a } else { b });
            }
        }
    }
    if sheet.is_empty() {
        return Err("disconnected end cap");
    }
    Ok(sheet)
}

fn minimum_cut(mut r: Vec<Map<usize, usize>>, source: usize, sink: usize) -> Vec<bool> {
    loop {
        let mut pred = vec![None; r.len()];
        pred[source] = Some(source);
        let mut queue = VecDeque::from([source]);
        while let Some(i) = queue.pop_front() {
            if i == sink {
                break;
            }
            for (&j, &w) in &r[i] {
                if w > 0 && pred[j].is_none() {
                    queue.push_back(j);
                    pred[j] = Some(i);
                }
            }
        }
        if pred[sink].is_none() {
            return pred.iter().map(Option::is_some).collect();
        }
        // Every path includes a unit internal face or its residual reverse.
        let mut v = sink;
        while v != source {
            let u = pred[v].unwrap();
            *r[u].get_mut(&v).unwrap() -= 1;
            *r[v].get_mut(&u).unwrap() += 1;
            v = u;
        }
    }
}
