//! Stock layers split only through intact material. Reuse the same
//! subhistory, interface and trace checks as for independent sweeps.
use super::*;

pub(super) fn build(
    input: &Json,
    stock: &Bounds,
    commands: &[&Json],
    tools: &[Extent],
) -> Option<Result<Spatial>> {
    if !commands[1..].iter().all(|c| {
        c.field("params")
            .and_then(|p| p.field("feature"))
            .and_then(|f| f.field("operation"))
            .and_then(Json::text)
            == Ok("cut")
    }) {
        return None;
    }
    let mut last = None;
    for d in 0..3 {
        let mut order: Vec<_> = (0..tools.len()).collect();
        order.sort_by_key(|&i| &tools[i].bounds[d][0]);
        let [lo, hi] = &stock[d];
        let mut planes = vec![lo.clone()];
        let mut end = lo;
        for &i in &order {
            let [a, b] = &tools[i].bounds[d];
            if a >= hi || b <= lo || a >= b {
                return Some(Err("cutter misses stock or has zero extent"));
            }
            if end != lo && a > end {
                let mid = (end + a) / Q::from_integer(2.into());
                if decimals(&mid).is_ok() {
                    planes.push(mid);
                }
            }
            end = end.max(b);
        }
        if planes.len() == 1 {
            continue;
        }
        planes.push(hi.clone());
        match stack(input, commands, tools, d, &planes) {
            Ok(b) => return Some(Ok(b)),
            Err(e) => last = Some(Err(e)),
        }
    }
    last
}

fn stack(
    input: &Json,
    commands: &[&Json],
    tools: &[Extent],
    d: usize,
    planes: &[Q],
) -> Result<Spatial> {
    let mut result: Option<Spatial> = None;
    for (index, span) in planes.windows(2).enumerate() {
        let mut selected = vec![commands[0]];
        for (&cmd, t) in commands[1..].iter().zip(tools) {
            if t.bounds[d][1] > span[0] && t.bounds[d][0] < span[1] {
                selected.push(cmd);
            }
        }
        let history = subhistory(input, &selected, d, &span[0], &span[1])?;
        let piece = match ColumnFrame::align(&history) {
            Ok(_) => Spatial {
                body: columns(&history)?,
                method: SpatialMethod::Separated,
            },
            Err(frame::MIXED) => {
                let ops = history
                    .field("script")
                    .unwrap_or(&history)
                    .field("commands")?
                    .items()?
                    .iter()
                    .collect::<Vec<_>>();
                let local = extent(ops[0])?;
                let tools = ops[1..]
                    .iter()
                    .map(|cmd| extent(cmd))
                    .collect::<Result<Vec<_>>>()?;
                crossing::build(&local.bounds, &ops, &tools, None)?
            }
            Err(e) => return Err(e),
        };
        // Positive homogeneous weights make the control hull sufficient.
        for p in &piece.body.parents {
            for h in &p.controls {
                if h[3] <= 0 {
                    return Err("invalid layer weight");
                }
                let x = Q::new(h[d].into(), h[3].into());
                if x < span[0] || x > span[1] {
                    return Err("control outside material layer");
                }
            }
        }
        if let Some(total) = &mut result {
            attach(
                &mut total.body,
                piece.body,
                d,
                &span[0],
                &format!("layer-{index}/"),
            )?;
            if let SpatialMethod::Synchronized { bound } = piece.method {
                total.method = SpatialMethod::Synchronized {
                    bound: match &total.method {
                        SpatialMethod::Synchronized { bound: old } => bound.max(old.clone()),
                        _ => bound,
                    },
                };
            }
        } else {
            result = Some(piece);
        }
    }
    result.ok_or("no material layer")
}
