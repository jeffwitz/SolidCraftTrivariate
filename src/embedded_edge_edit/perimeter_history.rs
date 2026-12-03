//! Replay complete cap edits from the original affine stock. Each cap has one
//! active record, including after a radius change or operation replacement.
use super::*;
use crate::edge_ops::{
    history::{decode_treat_edges_v1, encode_treat_edges_v1},
    request::native_perimeter,
};

pub(super) fn has_records(records: &[Json]) -> bool {
    records.first().is_some_and(|r| {
        r.field("selection")
            .and_then(|s| s.field("kind"))
            .and_then(Json::text)
            == Ok("outer_cap_edges")
    })
}

pub(super) fn is_history(model: &Json) -> bool {
    model
        .field("operations")
        .and_then(Json::items)
        .is_ok_and(has_records)
}

pub(super) fn rebuild(
    source: &Json,
    records: &[Json],
) -> Result<(NurbsBody, Vec<ConstructionReport>)> {
    if !matches!(records.len(), 1 | 2)
        || source.field("solidcraft_operand").is_ok()
        || is_operand(source)
    {
        return Err(error(
            RefusalCode::OperandNotNative,
            "invalid rectangular perimeter history",
        ));
    }
    let mut body = None;
    let mut seen = BTreeSet::new();
    let mut reports = Vec::new();
    for record in records {
        let request = decode_treat_edges_v1(source, record)
            .map_err(|e| error(RefusalCode::OperandNotNative, e))?;
        if encode_treat_edges_v1(&request) != *record {
            return Err(error(
                RefusalCode::OperandNotNative,
                "noncanonical or duplicate cap perimeter record",
            ));
        }
        let (cap, _) = native_perimeter::scope(source, &request.selection.target)?;
        if !seen.insert(cap.to_owned()) {
            return Err(error(
                RefusalCode::InteractionWithFeature,
                "a different treatment already occupies this cap",
            ));
        }
        let (next, report) = native_perimeter::construct_on(&request, body.as_ref())?;
        body = Some(next);
        reports.push(report);
    }
    Ok((
        body.ok_or_else(|| error(RefusalCode::OperandNotNative, "empty perimeter history"))?,
        reports,
    ))
}

pub(super) fn apply(
    request: &EdgeTreatmentRequest,
) -> Result<(Json, ConstructionReport, NurbsBody)> {
    let source = request
        .operand
        .field("source_model")
        .map_err(|e| error(RefusalCode::OperandNotNative, e))?;
    let (name, walls) = native_perimeter::scope(source, &request.selection.target)?;
    let mut records = request
        .operand
        .field("operations")
        .and_then(Json::items)
        .map_err(|e| error(RefusalCode::OperandNotNative, e))?
        .to_vec();
    let mut index = None;
    for (i, record) in records.iter().enumerate() {
        let old = decode_treat_edges_v1(source, record)
            .map_err(|e| error(RefusalCode::OperandNotNative, e))?;
        let (cap, existing) = native_perimeter::scope(source, &old.selection.target)?;
        if name == cap {
            if walls.len() != existing.len() || !walls.iter().all(|w| existing.contains(w)) {
                return Err(error(
                    RefusalCode::InteractionWithFeature,
                    "another treatment occupies the selected cap",
                ));
            }
            index = Some(i);
        }
    }
    let record = encode_treat_edges_v1(request);
    let previous = if let Some(i) = index {
        let (_, mut reports) = rebuild(source, &records)?;
        records[i] = record;
        Some(reports.remove(i))
    } else {
        records.push(record);
        None
    };
    let (body, mut reports) = rebuild(source, &records)?;
    let mut report = reports.remove(index.unwrap_or(records.len() - 1));
    if let Some(previous) = previous {
        for chain in &mut report.chains {
            let old = previous
                .chains
                .iter()
                .find(|c| c.chain_id == chain.chain_id)
                .ok_or_else(|| {
                    error(
                        RefusalCode::HostIdentificationFailed,
                        "replacement perimeter differs from the original selection",
                    )
                })?;
            let q = |v: RationalMeasure| {
                num_rational::BigRational::new(v.numerator.into(), v.denominator.into())
            };
            let measure = crate::edge_ops::curved_volume::measure;
            chain.signed_volume_change_mm3 =
                measure(&(q(chain.signed_volume_change_mm3) - q(old.signed_volume_change_mm3)))?;
            // A linear bevel has exact volume. Round cap reports carry a
            // rational interval for pi; the radii of two intervals add.
            let bounds = [
                old.signed_volume_error_bound_mm3,
                chain.signed_volume_error_bound_mm3,
            ];
            chain.signed_volume_error_bound_mm3 = if bounds.iter().any(Option::is_some) {
                Some(measure(&bounds.into_iter().flatten().map(q).sum())?)
            } else {
                None
            };
        }
    }
    Ok((
        envelope(
            source.clone(),
            &PreparationPolicy::default(),
            records,
            &body,
        ),
        report,
        body,
    ))
}
