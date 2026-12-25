//! Explicit change of source parameters on a *copy* of a column recipe.
//! No caller of the original fixed-clock builder enters this module.
use crate::{
    curved_skeleton::{self, Span},
    exact::{
        bezier::{remove_common_factor, Q},
        speed::change_clock,
        vector::encode_homogeneous_q,
    },
    json::Json,
};
use num_traits::{One, Zero};

/// On this interval, normalized local s maps to source local
/// lambda*s / (1-s+lambda*s). All unlisted spans keep their clocks.
#[derive(Clone, Debug, PartialEq)]
pub struct ClockChange {
    pub operation_id: String,
    pub entity_id: String,
    pub span_index: usize,
    pub interval: [Q; 2],
    pub lambda: Q,
}

type Result<T> = std::result::Result<T, &'static str>;

fn field_mut<'a>(obj: &'a mut Json, key: &str) -> Result<&'a mut Json> {
    let Json::Object(map) = obj else {
        return Err("expected object");
    };
    map.get_mut(key).ok_or("missing field")
}

fn rewrite(
    entity: &mut Json,
    spans: &[Span],
    offset: usize,
    op: &str,
    changes: &mut Vec<ClockChange>,
) -> Result<()> {
    let mut controls: Vec<[Q; 4]> = Vec::new();
    for (i, s) in spans.iter().enumerate() {
        let mut net = s.controls.clone();
        if (i + offset) % 2 == 1 && net[0][2] != net[2][2] {
            let lambda = &net[0][2] / &net[2][2];
            net = change_clock(&net, &lambda);
            let source = s.source.as_ref().ok_or("missing parameter interval")?;
            changes.push(ClockChange {
                operation_id: op.to_owned(),
                entity_id: s.entity_id.clone(),
                span_index: source.span_index,
                interval: source.interval.clone(),
                lambda,
            });
        }
        let scale = controls.last().map_or_else(Q::one, |h| &h[3] / &net[0][2]);
        for (j, [x, y, w]) in net.into_iter().enumerate() {
            let h = [x * &scale, y * &scale, Q::zero(), w * &scale];
            if i > 0 && j == 0 {
                if controls.last() != Some(&h) {
                    return Err("discontinuous entity");
                }
            } else {
                controls.push(h)
            }
        }
    }
    let out = encode_homogeneous_q(&controls)?
        .into_iter()
        .map(|[x, y, _, w]| Json::Array([x, y, w].map(|v| Json::Number(v.to_string())).into()))
        .collect();
    *field_mut(entity, "controls")? = Json::Array(out);
    Ok(())
}

fn balance(contour: &mut Json, op: &str, changes: &mut Vec<ClockChange>) -> Result<()> {
    if contour.field("nurbs_entities").is_err() {
        return Ok(());
    }
    let Json::Array(entities) = field_mut(contour, "nurbs_entities")? else {
        return Err("expected entity list");
    };
    let mut groups = vec![];
    let mut product = [Q::one(), Q::one()];
    let mut count = 0;
    for entity in entities.iter() {
        let spans = curved_skeleton::nurbs_entity(entity)?;
        // Preserve knot multiplicities. Only composite quadratic Beziers
        // have independent clocks at every interior break.
        if entity.field("degree")?.number::<usize>()? != 2
            || entity.field("controls")?.items()?.len() != 2 * spans.len() + 1
        {
            return Ok(());
        }
        for s in &spans {
            if s.corner_profile || remove_common_factor(&s.controls).len() != 3 {
                return Ok(());
            }
            product[count % 2] *= &s.controls[2][2] / &s.controls[0][2];
            count += 1;
        }
        groups.push(spans)
    }
    // Inverting the odd ratios only closes the cycle if the two
    // alternating products agree. Leave all other loops as supplied.
    if count % 2 != 0 || product[0] != product[1] || product[0].is_one() {
        return Ok(());
    }
    let mut offset = 0;
    for (entity, spans) in entities.iter_mut().zip(groups) {
        rewrite(entity, &spans, offset, op, changes)?;
        offset += spans.len();
    }
    Ok(())
}

/// Return a separately replayable history and the exact nonidentity
/// parameter maps. Use only the returned history with its resulting body.
pub fn normalize_clocks(recipe: &Json) -> Result<(Json, Vec<ClockChange>)> {
    let input = curved_skeleton::column_input(recipe)?;
    let mut copy = recipe.clone();
    let mut changes = vec![];
    balance(
        field_mut(&mut copy, "outer")?,
        &input.base_operation_id,
        &mut changes,
    )?;
    let Json::Array(ops) = field_mut(&mut copy, "operations")? else {
        return Err("expected operation list");
    };
    for (item, op) in ops.iter_mut().zip(&input.operations) {
        balance(item, &op.operation_id, &mut changes)?
    }
    curved_skeleton::column_input(&copy)?;
    Ok((copy, changes))
}
