//! Exact nesting of certified loops. The planar cell of each loop
//! excludes its immediate children, including children with no material.
use super::*;

type Plan = (Vec<Column>, BTreeSet<String>);
type Band = ([Q; 2], [String; 2]);

fn band(input: &Sketch, operations: Vec<&Operation>) -> Result<Option<Band>> {
    let mut breaks = BTreeSet::from([Q::zero(), input.height.clone()]);
    for op in &operations {
        breaks.extend(op.z.clone());
    }
    let mut interval: Option<[Q; 2]> = None;
    let levels: Vec<_> = breaks.into_iter().collect();
    for pair in levels.windows(2) {
        let occupied = operations
            .iter()
            .filter(|o| o.z[0] <= pair[0] && pair[1] <= o.z[1])
            .fold(pair[1] <= input.height, |_, op| op.add);
        if !occupied {
            continue;
        }
        match &mut interval {
            None => interval = Some([pair[0].clone(), pair[1].clone()]),
            Some(z) if z[1] == pair[0] => z[1] = pair[1].clone(),
            _ => return Err("disconnected vertical material".into()),
        }
    }
    Ok(interval.map(|z| {
        let caps = [0, 1].map(|i| {
            operations
                .iter()
                .rev()
                .find(|o| o.z[if o.add { i } else { 1 - i }] == z[i])
                .map_or_else(
                    || input.base_operation_id.clone(),
                    |o| o.operation_id.clone(),
                )
        });
        (z, caps)
    }))
}

fn cell(outer: Loop, holes: Vec<Operation>, (z, caps): Band) -> Column {
    let height = &z[1] - &z[0];
    let mut sketch = Sketch {
        outer,
        base_operation_id: caps[0].clone(),
        operations: holes,
        height,
    };
    for o in &mut sketch.operations {
        o.add = false;
        o.z = [Q::zero(), sketch.height.clone()];
    }
    Column { sketch, z, caps }
}

pub(super) fn plan(input: Sketch) -> Result<Plan> {
    if input
        .operations
        .iter()
        .any(|o| o.add && o.z[0] != input.height)
    {
        return Err("only additions above stock are supported".into());
    }
    // Choose the topology before planning any chart. Never retry a failed
    // regularity, storage or incidence check on a different partition.
    let input = match curved_skeleton::disjoint_boundaries(input.clone()) {
        Ok(s) => s,
        Err(_) => {
            if let Ok(plan) = clip::strip(input.clone()) {
                return Ok(plan);
            }
            return arrangement::assemble(input);
        }
    };
    let loops: Vec<_> = std::iter::once(&input.outer)
        .chain(input.operations.iter().map(|o| &o.contour))
        .collect();
    let polygons: Vec<Vec<_>> = loops
        .iter()
        .map(|l| l.spans.iter().map(|s| affine(&s.controls[0])).collect())
        .collect();
    let ancestors: Vec<Vec<_>> = polygons
        .iter()
        .enumerate()
        .map(|(i, p)| {
            (0..loops.len())
                .filter(|&j| j != i && planar::inside(&polygons[j], &p[0]))
                .collect()
        })
        .collect();
    if !ancestors[0].is_empty() || ancestors[1..].iter().any(|a| !a.contains(&0)) {
        return Err("column outside stock".into());
    }
    let parent: Vec<_> = ancestors
        .iter()
        .map(|a| a.iter().copied().max_by_key(|j| ancestors[*j].len()))
        .collect();
    let mut bands = vec![];
    for (i, a) in ancestors.iter().enumerate() {
        let ops = input
            .operations
            .iter()
            .enumerate()
            .filter(|(k, _)| i == k + 1 || a.contains(&(k + 1)))
            .map(|(_, op)| op)
            .collect();
        bands.push(band(&input, ops)?);
    }
    let mut shared = BTreeSet::new();
    let mut cells = vec![];
    for (i, b) in bands.iter().enumerate() {
        let Some(b) = b else { continue };
        if let Some(p) = parent[i] {
            if bands[p].is_none() {
                return Err("isolated material column".into());
            }
            shared.extend(loops[i].spans.iter().map(|s| s.entity_id.clone()));
        }
        let holes = input
            .operations
            .iter()
            .enumerate()
            .filter(|(k, _)| parent[k + 1] == Some(i))
            .map(|(_, o)| o.clone())
            .collect();
        cells.push(cell(loops[i].clone(), holes, b.clone()));
    }
    Ok((cells, shared))
}

pub(super) mod arrangement;
mod clip;
