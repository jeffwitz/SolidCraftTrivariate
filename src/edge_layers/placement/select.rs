//! Exact witness verification after matching both declared design owners.
//! Only propagate over connected edges between the same smooth supports.
use super::*;

pub(crate) enum NamedSupport {
    Plane(Point3),
    Bevel(Point3),
    Cylinder(Option<Box<margin::Cylinder>>),
    Sketch { id: u64, curve: String },
}

pub(crate) struct Seed {
    pub point: Point3,
    pub faces: [(String, NamedSupport); 2],
}

fn contains(s: &Stock, arcs: &Map<Edge, support::Tube>, e: Edge, p: &Point3) -> bool {
    let [a, b] = e.map(|v| &s.view.points[v]);
    if let Some(t) = arcs.get(&e) {
        if !t.contains(p) || t.projection(a) != t.projection(p) {
            return false;
        }
        let (u, v, z) = (t.radial(a), t.radial(b), t.radial(p));
        let n = cross(&u, &v);
        dot(&n, &n).is_positive()
            && !dot(&cross(&u, &z), &n).is_negative()
            && !dot(&cross(&z, &v), &n).is_negative()
    } else {
        let (u, v) = (difference(p, a), difference(b, p));
        cross(&u, &v).iter().all(Zero::is_zero) && !dot(&u, &v).is_negative()
    }
}

pub(super) fn resolve(
    body: &WideNurbsBody,
    s: &Stock,
    seeds: &[Seed],
) -> std::result::Result<Vec<Edge>, String> {
    let arcs = s.angular()?;
    let labels = s.topology.supports(&s.view.turns)?;
    // A coplanar Boolean union may retain one name over fragments of
    // several tools. Follow only real seams between like planes. Never
    // infer an owner across a gap, a fillet or a tangent cylinder.
    let mut seams = s.view.turns.clone();
    for (&e, t) in &mut seams {
        let pair = &s.topology.boundary[&e];
        if *t == Turn::Smooth && pair.iter().any(|f| s.tube(f).is_some()) {
            *t = Turn::Convex;
        }
    }
    let planes = s.topology.supports(&seams)?;
    let mut owners = Map::<Face, Set<&str>>::new();
    for (&f, &j) in &s.view.regions {
        let line = &body.boundary_regions[j].lineage;
        let set = owners.entry(planes[&f]).or_default();
        if let Ok(id) = line.field("operation_id").and_then(|k| k.text()) {
            set.insert(id);
        }
        if let Ok(ids) = line.field("operation_ids").and_then(|k| k.items()) {
            set.extend(ids.iter().filter_map(|k| k.text().ok()));
        }
    }
    let mut groups = Map::<_, Vec<_>>::new();
    for (&e, pair) in &s.topology.boundary {
        if s.view.turns[&e] != Turn::Smooth {
            groups
                .entry(key([labels[&pair[0]], labels[&pair[1]]]))
                .or_default()
                .push(e);
        }
    }
    let mut selection = Set::new();
    let mut witnesses = Set::new();
    for pick in seeds {
        let matches = |f: Face, i: usize| {
            let (op, support) = &pick.faces[i];
            owners[&planes[&f]].contains(op.as_str())
                && match support {
                    NamedSupport::Plane(n) => s.tube(&f).is_none() && s.normals[&f] == *n,
                    NamedSupport::Bevel(n) => {
                        let line = &body.boundary_regions[s.view.regions[&f]].lineage;
                        s.tube(&f).is_none()
                            && s.normals[&f] == *n
                            && line.field("operation_id").and_then(|v| v.text()) == Ok(op.as_str())
                            && line.field("role").and_then(|v| v.text()) == Ok("edge_finish")
                    }
                    NamedSupport::Cylinder(_) => s.tube(&f).is_some(),
                    NamedSupport::Sketch { id, curve } => {
                        body.boundary_regions[s.view.regions[&f]].sketch_side(op, Some(*id), curve)
                    }
                }
        };
        let mut found = None;
        let mut hits = Set::new();
        for edges in groups.values() {
            for &e in edges {
                let pair = &s.topology.boundary[&e];
                if !(0..2).any(|i| matches(pair[0], i) && matches(pair[1], 1 - i))
                    || !contains(s, &arcs, e, &pick.point)
                {
                    continue;
                }
                hits.insert(e);
                let mut todo = vec![e];
                let mut chain = Set::new();
                while let Some(k) = todo.pop() {
                    if chain.insert(k) {
                        todo.extend(
                            edges
                                .iter()
                                .filter(|l| k.iter().any(|v| l.contains(v)))
                                .copied(),
                        );
                    }
                }
                if found.replace(chain.clone()).is_some_and(|x| x != chain) {
                    return Err("ambiguous named edge witness".into());
                }
            }
        }
        let chain = found.ok_or("no sharp chain with both named faces and witness")?;
        // An earlier edit can join distinct named edges into one tangent
        // chain. Check every witness before taking the union. A repeated
        // pick on the same sharp segment still indicates a broken request.
        if !witnesses.is_disjoint(&hits) {
            return Err("duplicate named edge witness".into());
        }
        witnesses.extend(hits);
        selection.extend(chain);
    }
    Ok(selection.into_iter().collect())
}
