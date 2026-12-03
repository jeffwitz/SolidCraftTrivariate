use super::*;
use crate::{
    embedded_edge_prepare::{
        prepare_embedded_edges, PreparationError, PreparationPolicy, PreparationReport,
    },
    json::object,
    nurbs_body::codec,
};

pub const SCHEMA: &str = "embedded_nurbs_operand_v1";
const MAX_OPERATIONS: usize = 1024;

fn policy_json(policy: &PreparationPolicy) -> Json {
    object([
        (
            "single_corner_alpha",
            codec::ratio(policy.single_corner_alpha),
        ),
        (
            "single_corner_beta",
            codec::ratio(policy.single_corner_beta),
        ),
        (
            "diamond_half_diagonal",
            codec::ratio(policy.diamond_half_diagonal),
        ),
        (
            "collar_clearance_fraction",
            codec::ratio(policy.collar_clearance_fraction),
        ),
    ])
}
fn policy(value: &Json) -> std::result::Result<PreparationPolicy, &'static str> {
    value.keys(&[
        "single_corner_alpha",
        "single_corner_beta",
        "diamond_half_diagonal",
        "collar_clearance_fraction",
    ])?;
    Ok(PreparationPolicy {
        single_corner_alpha: codec::parse_ratio(value.field("single_corner_alpha")?)?,
        single_corner_beta: codec::parse_ratio(value.field("single_corner_beta")?)?,
        diamond_half_diagonal: codec::parse_ratio(value.field("diamond_half_diagonal")?)?,
        collar_clearance_fraction: codec::parse_ratio(value.field("collar_clearance_fraction")?)?,
    })
}

fn preparation_error(e: PreparationError) -> RequestFailure {
    let code = match &e {
        PreparationError::InvalidOperand(_) => RefusalCode::OperandNotNative,
        PreparationError::MissingLineage(_) => RefusalCode::LineageUnavailable,
        PreparationError::UnsupportedPrism(_) => RefusalCode::UnsupportedEdgeClass,
        PreparationError::Certificate(_) => RefusalCode::CertificateIndeterminate,
        PreparationError::ArithmeticOverflow(_) => RefusalCode::ArithmeticOverflow,
        _ => RefusalCode::SectionPlannerRefused,
    };
    error(code, format!("native edge preparation refused: {e:?}"))
}

fn envelope(
    source: Json,
    policy: &PreparationPolicy,
    operations: Vec<Json>,
    body: &NurbsBody,
) -> Json {
    object([
        ("schema", Json::String(SCHEMA.into())),
        ("source_model", source),
        ("preparation", policy_json(policy)),
        ("operations", Json::Array(operations)),
        ("body", body.to_json()),
    ])
}

pub(crate) fn record_parent_lip(request: &EdgeTreatmentRequest, body: &NurbsBody) -> Json {
    envelope(
        request.operand.clone(),
        &PreparationPolicy::default(),
        vec![crate::edge_ops::history::encode_treat_edges_v1(request)],
        body,
    )
}

/// Construct the native source state explicitly. Further edge operations use
/// the same public request API and keep this state's parent identities.
fn verified_source(source: &Json) -> Result<Json> {
    if is_operand(source) {
        return Err(error(
            RefusalCode::OperandNotNative,
            "operand is already prepared; edit its existing parents",
        ));
    }
    let source = crate::edge_treatment_complex::audited_operand_geometry(source)
        .map_err(|e| error(RefusalCode::OperandNotNative, e))?;
    let report =
        crate::interchange::audit(&source).map_err(|e| error(RefusalCode::OperandNotNative, e))?;
    if report.field("status").and_then(Json::text) != Ok("valid") {
        return Err(error(
            RefusalCode::OperandNotNative,
            "source material audit is not valid",
        ));
    }
    Ok(source)
}

pub fn prepare_operand(
    source: &Json,
    policy: &PreparationPolicy,
) -> Result<(Json, PreparationReport)> {
    let source = verified_source(source)?;
    let prepared = prepare_embedded_edges(&source, policy).map_err(preparation_error)?;
    Ok((
        envelope(source, policy, Vec::new(), &prepared.body),
        prepared.report,
    ))
}

fn replay(model: &Json) -> Result<(State, Option<ConstructionReport>)> {
    let read = || -> std::result::Result<_, &'static str> {
        model.keys(&[
            "schema",
            "source_model",
            "preparation",
            "operations",
            "body",
        ])?;
        if !is_operand(model) {
            return Err("unknown prepared-parent operand format");
        }
        let policy = policy(model.field("preparation")?)?;
        if policy_json(&policy) != *model.field("preparation")? {
            return Err("noncanonical preparation parameters");
        }
        Ok((
            model.field("source_model")?,
            policy,
            model.field("operations")?.items()?,
        ))
    };
    let (source, policy, operations) =
        read().map_err(|e| error(RefusalCode::OperandNotNative, e))?;
    if operations.len() > MAX_OPERATIONS {
        return Err(error(
            RefusalCode::ClosureBudgetExceeded,
            "native operation replay budget exceeded",
        ));
    }
    // A curved lip keeps the audited preceding edit history as its source.
    // Rebuild its unchanged parent layout and its edited wall from that source.
    if source.field("solidcraft_operand").is_ok() {
        let [record] = operations else {
            return Err(error(
                RefusalCode::UnsupportedEdgeClass,
                "unsupported curved parent edit sequence",
            ));
        };
        let canonical = crate::edge_treatment_complex::audited_operand_geometry(source)
            .map_err(|e| error(RefusalCode::OperandNotNative, e))?;
        let request = crate::edge_ops::history::decode_treat_edges_v1(&canonical, record)
            .map_err(|e| error(RefusalCode::OperandNotNative, e))?;
        let (body, report) = crate::edge_ops::curved_parent_edit::try_construct(&request)
            .ok_or_else(|| {
                error(
                    RefusalCode::UnsupportedEdgeClass,
                    "no curved parent chain in history",
                )
            })??;
        if policy_json(&policy) != policy_json(&PreparationPolicy::default())
            || crate::edge_ops::history::encode_treat_edges_v1(&request) != *record
            || model.field("body").ok() != Some(&body.to_json())
        {
            return Err(error(
                RefusalCode::OperandNotNative,
                "curved parent history differs from stored result",
            ));
        }
        return Ok((
            State {
                baseline: body.clone(),
                current: body,
                latest: BTreeMap::new(),
                latest_parent_ids: BTreeMap::new(),
            },
            Some(report),
        ));
    }
    if verified_source(source)? != *source {
        return Err(error(
            RefusalCode::OperandNotNative,
            "history source is not canonical legacy geometry",
        ));
    }
    let baseline = prepare_embedded_edges(source, &policy)
        .map_err(preparation_error)?
        .body;
    let mut state = State {
        current: baseline.clone(),
        baseline,
        latest: BTreeMap::new(),
        latest_parent_ids: BTreeMap::new(),
    };
    for (i, record) in operations.iter().enumerate() {
        let request = crate::edge_ops::history::decode_treat_edges_v1(&Json::Null, record)
            .map_err(|e| error(RefusalCode::OperandNotNative, e))?;
        if crate::edge_ops::history::encode_treat_edges_v1(&request) != *record {
            return Err(error(
                RefusalCode::OperandNotNative,
                "noncanonical native treatment record",
            ));
        }
        construct(&mut state, &request, i)?;
    }
    let stored = model
        .field("body")
        .map_err(|e| error(RefusalCode::OperandNotNative, e))?;
    if state.current.to_json() != *stored {
        return Err(error(
            RefusalCode::OperandNotNative,
            "native parent geometry/topology/lineage differs from exact history replay",
        ));
    }
    Ok((state, None))
}

/// Recover the one replaceable edge of a replayed curved-lip operand.
pub(super) fn lip_key(model: &Json) -> Option<EdgeKey> {
    model
        .field("source_model")
        .ok()?
        .field("solidcraft_operand")
        .ok()?;
    let [record] = model.field("operations").ok()?.items().ok()? else {
        return None;
    };
    let prior = crate::edge_ops::history::decode_treat_edges_v1(&Json::Null, record).ok()?;
    selected(&prior).ok()
}

pub fn audit_operand(model: &Json) -> Result<NurbsBody> {
    Ok(replay(model)?.0.current)
}

pub fn export_operand_step(model: &Json) -> Result<String> {
    audit_operand(model)?
        .export_step()
        .map_err(|e| error(RefusalCode::ClosureBudgetExceeded, e))
}

pub(super) fn transaction(request: &EdgeTreatmentRequest) -> Result<(Json, ConstructionReport)> {
    let selection = selected(request)?;
    if let Some(key) = lip_key(&request.operand) {
        if selection != key || !matches!(request.operation, EdgeOperation::Fillet { .. }) {
            return Err(error(
                RefusalCode::UnsupportedEdgeClass,
                "select a contact of the same curved lip to replace its fillet",
            ));
        }
        let (_, prior) = replay(&request.operand)?;
        let prior = prior.ok_or_else(|| {
            error(
                RefusalCode::OperandNotNative,
                "missing replayed fillet report",
            )
        })?;
        let mut replacement = request.clone();
        replacement.operand = request
            .operand
            .field("source_model")
            .map_err(|e| error(RefusalCode::OperandNotNative, e))?
            .clone();
        return match treat_edges(replacement) {
            EdgeTreatmentOutcome::Accepted { model, mut report } => {
                let [old] = prior.chains.as_slice() else {
                    return Err(error(
                        RefusalCode::OperandNotNative,
                        "ambiguous previous fillet",
                    ));
                };
                let [new] = report.chains.as_mut_slice() else {
                    return Err(error(
                        RefusalCode::OperandNotNative,
                        "ambiguous replacement fillet",
                    ));
                };
                let scalar = |r: RationalMeasure| {
                    num_rational::BigRational::new(r.numerator.into(), r.denominator.into())
                };
                let measure = crate::edge_ops::curved_volume::measure;
                new.signed_volume_change_mm3 = measure(
                    &(scalar(new.signed_volume_change_mm3) - scalar(old.signed_volume_change_mm3)),
                )?;
                new.signed_volume_error_bound_mm3 = match (
                    new.signed_volume_error_bound_mm3,
                    old.signed_volume_error_bound_mm3,
                ) {
                    (Some(a), Some(b)) => Some(measure(&(scalar(a) + scalar(b)))?),
                    _ => None,
                };
                Ok((model, report))
            }
            EdgeTreatmentOutcome::Refused { code, details, .. } => {
                Err(RequestFailure { code, details })
            }
        };
    }
    let (mut state, _) = replay(&request.operand)?;
    let mut operations = request
        .operand
        .field("operations")
        .and_then(Json::items)
        .map_err(|e| error(RefusalCode::OperandNotNative, e))?
        .to_vec();
    if operations.len() == MAX_OPERATIONS {
        return Err(error(
            RefusalCode::ClosureBudgetExceeded,
            "native operation replay budget exceeded",
        ));
    }
    let report = construct(&mut state, request, operations.len())?;
    operations.push(crate::edge_ops::history::encode_treat_edges_v1(request));
    let source = request
        .operand
        .field("source_model")
        .map_err(|e| error(RefusalCode::OperandNotNative, e))?
        .clone();
    let parameters = policy(
        request
            .operand
            .field("preparation")
            .map_err(|e| error(RefusalCode::OperandNotNative, e))?,
    )
    .map_err(|e| error(RefusalCode::OperandNotNative, e))?;
    Ok((
        envelope(source, &parameters, operations, &state.current),
        report,
    ))
}
