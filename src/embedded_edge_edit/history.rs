#[path = "perimeter_history.rs"]
mod perimeter;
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

/// Extract the current boundary for a through-cut after one or two perimeter edits.
pub(crate) fn replay_caps_for_cut(
    source: &Json,
    records: &[Json],
) -> std::result::Result<Json, &'static str> {
    let (body, _) = perimeter::rebuild(source, records)
        .map_err(|_| "profile_cut_invalid_persistent_cap_history")?;
    body.conforming_view()
        .map_err(|_| "profile_cut_invalid_persistent_cap_boundary")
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

/// Immutable data shared only across operations replayed from this audited
/// sharp operand. Every edited candidate retains its own certificates.
pub(crate) struct ParentEdgeReference {
    canonical_source: Json,
    pub(crate) parents: NurbsBody,
    pub(crate) chains: Vec<crate::edge_ops::request::ClassifiedChain>,
}

impl ParentEdgeReference {
    fn new(source: Json) -> Result<Self> {
        let audit = crate::complex_audit::audit_native_model(&source)
            .map_err(|e| error(RefusalCode::OperandNotNative, e))?;
        let parents = NurbsBody::from_audited_legacy(&source, &audit)
            .map_err(|e| error(RefusalCode::OperandNotNative, e))?;
        let chains = crate::edge_ops::request::classify_audited_model(&source)?;
        Ok(Self {
            canonical_source: source,
            parents,
            chains,
        })
    }
}

struct LipHistory {
    reference: ParentEdgeReference,
    reports: Vec<ConstructionReport>,
}

fn construct_parent_edge(
    reference: &ParentEdgeReference,
    request: &EdgeTreatmentRequest,
    current: Option<&NurbsBody>,
) -> Result<(NurbsBody, ConstructionReport)> {
    crate::edge_ops::curved_parent_edit::try_construct_on(request, current, Some(reference))
        .or_else(|| {
            crate::edge_ops::exterior_parent_edit::try_construct_on(
                request,
                current,
                &reference.parents,
            )
        })
        .ok_or_else(|| {
            error(
                RefusalCode::UnsupportedEdgeClass,
                "no native parent constructor for the selected edge and its current incident faces",
            )
        })?
}

fn replay_lips(
    reference: &ParentEdgeReference,
    records: &[Json],
) -> Result<(NurbsBody, Vec<ConstructionReport>)> {
    let mut body = None;
    let mut reports = Vec::with_capacity(records.len());
    let mut seen = BTreeSet::new();
    for record in records {
        let request =
            crate::edge_ops::history::decode_treat_edges_v1(&reference.canonical_source, record)
                .map_err(|e| error(RefusalCode::OperandNotNative, e))?;
        if crate::edge_ops::history::encode_treat_edges_v1(&request) != *record
            || !seen.insert(selected(&request)?)
        {
            return Err(error(
                RefusalCode::OperandNotNative,
                "invalid or repeated native parent edge history record",
            ));
        }
        let (candidate, report) = construct_parent_edge(reference, &request, body.as_ref())?;
        body = Some(candidate);
        reports.push(report);
    }
    Ok((
        body.ok_or_else(|| {
            error(
                RefusalCode::OperandNotNative,
                "empty native parent edge history",
            )
        })?,
        reports,
    ))
}

fn replay(model: &Json) -> Result<(State, Option<LipHistory>)> {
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
    if perimeter::has_records(operations) {
        let (body, _) = perimeter::rebuild(source, operations)?;
        if policy_json(&policy) != policy_json(&PreparationPolicy::default())
            || model.field("body").ok() != Some(&body.to_json())
        {
            return Err(error(
                RefusalCode::OperandNotNative,
                "stored perimeter differs from exact parent replay",
            ));
        }
        return Ok((
            State {
                baseline: body.clone(),
                current: body,
                latest: BTreeMap::new(),
                latest_parent_ids: BTreeMap::new(),
            },
            None,
        ));
    }
    // A curved lip keeps the audited preceding edit history as its source.
    // Rebuild its unchanged parent layout and its edited wall from that source.
    if source.field("solidcraft_operand").is_ok() {
        let canonical = crate::edge_treatment_complex::audited_operand_geometry(source)
            .map_err(|e| error(RefusalCode::OperandNotNative, e))?;
        let reference = ParentEdgeReference::new(canonical)?;
        let (body, reports) = replay_lips(&reference, operations)?;
        if policy_json(&policy) != policy_json(&PreparationPolicy::default())
            || model.field("body").ok() != Some(&body.to_json())
        {
            return Err(error(
                RefusalCode::OperandNotNative,
                "native parent edge history differs from stored result",
            ));
        }
        return Ok((
            State {
                baseline: body.clone(),
                current: body,
                latest: BTreeMap::new(),
                latest_parent_ids: BTreeMap::new(),
            },
            Some(LipHistory { reference, reports }),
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

/// Semantic identities of the active parent-edge treatments in history order.
pub(super) fn lip_keys(model: &Json) -> Vec<EdgeKey> {
    if !perimeter::is_history(model)
        && !model
            .field("source_model")
            .is_ok_and(|s| s.field("solidcraft_operand").is_ok())
    {
        return Vec::new();
    }
    model
        .field("operations")
        .and_then(Json::items)
        .unwrap_or_default()
        .iter()
        .filter_map(|record| {
            let request =
                crate::edge_ops::history::decode_treat_edges_v1(&Json::Null, record).ok()?;
            selected(&request).ok()
        })
        .collect()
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
    let (state, lips) = replay(&request.operand)?;
    if perimeter::is_history(&request.operand) {
        let (model, report, _) = perimeter::apply(request)?;
        return Ok((model, report));
    }
    let selection = selected(request)?;
    let (model, report, _) = apply_verified(request, selection, state, lips)?;
    Ok((model, report))
}

/// Authenticated, request-local native state. Its constructor replays and
/// compares the complete envelope before exposing selection or editing.
pub struct AuthenticatedEdgeSession {
    model: Json,
    state: State,
    lips: Option<LipHistory>,
}

/// Opaque proof that the model, report and projection came from one
/// successful certified edit of an authenticated operand.
pub struct AuthenticatedEdgeResult(Json, ConstructionReport, HostProjection);

impl AuthenticatedEdgeResult {
    pub fn into_parts(self) -> (Json, ConstructionReport, HostProjection) {
        (self.0, self.1, self.2)
    }
}

impl AuthenticatedEdgeSession {
    pub fn authenticate(model: Json) -> Result<Self> {
        let (state, lips) = replay(&model)?;
        Ok(Self { model, state, lips })
    }

    pub fn model(&self) -> &Json {
        &self.model
    }

    /// The caller compares this boundary to the displayed STEP before editing.
    pub fn projection(&self) -> Result<HostProjection> {
        HostProjection::from_verified_body(&self.model, &self.state.current)
    }

    /// Consume the verified state. The candidate is projected only after
    /// its native constructor and geometric certificates succeed.
    pub fn apply(self, request: EdgeTreatmentRequest) -> Result<AuthenticatedEdgeResult> {
        if request.operand != self.model {
            return Err(error(
                RefusalCode::OperandNotNative,
                "edge request differs from the authenticated native operand",
            ));
        }
        let (model, report, body) = if perimeter::is_history(&self.model) {
            perimeter::apply(&request)?
        } else {
            let selection = selected(&request)?;
            apply_verified(&request, selection, self.state, self.lips)?
        };
        let projection = HostProjection::from_verified_body(&model, &body)?;
        Ok(AuthenticatedEdgeResult(model, report, projection))
    }
}

fn apply_verified(
    request: &EdgeTreatmentRequest,
    selection: EdgeKey,
    mut state: State,
    lips: Option<LipHistory>,
) -> Result<(Json, ConstructionReport, NurbsBody)> {
    if let Some(history) = lips {
        return curved_transaction(request, selection, &state.current, history);
    }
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
        state.current,
    ))
}

fn curved_transaction(
    request: &EdgeTreatmentRequest,
    selection: EdgeKey,
    current: &NurbsBody,
    history: LipHistory,
) -> Result<(Json, ConstructionReport, NurbsBody)> {
    let original = &request.operand;
    let source = original
        .field("source_model")
        .map_err(|e| error(RefusalCode::OperandNotNative, e))?;
    let mut records = original
        .field("operations")
        .and_then(Json::items)
        .map_err(|e| error(RefusalCode::OperandNotNative, e))?
        .to_vec();
    let record = crate::edge_ops::history::encode_treat_edges_v1(request);
    let (body, report) =
        if let Some(index) = lip_keys(original).iter().position(|key| key == &selection) {
            records[index] = record;
            // Rebuild every active edit from the immutable source so replacement
            // does not accumulate knots or erase a subsequent independent edit.
            let (body, reports) = replay_lips(&history.reference, &records)?;
            let mut report = reports[index].clone();
            replacement_volume(&mut report, &reports[index..], &history.reports[index..])?;
            report.chains[0].affected_blocks = body
                .parents
                .iter()
                .filter(|p| current.parent(&p.id).ok() != Some(*p))
                .map(|p| p.id.clone())
                .collect();
            (body, report)
        } else {
            if records.len() >= MAX_OPERATIONS {
                return Err(error(
                    RefusalCode::ClosureBudgetExceeded,
                    "native operation replay budget exceeded",
                ));
            }
            let mut source_request = request.clone();
            source_request.operand = history.reference.canonical_source.clone();
            let result = construct_parent_edge(&history.reference, &source_request, Some(current))?;
            records.push(record);
            result
        };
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

/// A later treatment may have a different overlap when an earlier setback changes.
/// Its replayed incremental material change and uncertainty contribute to the replacement.
fn replacement_volume(
    report: &mut ConstructionReport,
    new_suffix: &[ConstructionReport],
    old_suffix: &[ConstructionReport],
) -> Result<()> {
    use num_rational::BigRational;
    use num_traits::Zero;
    let scalar = |r: RationalMeasure| BigRational::new(r.numerator.into(), r.denominator.into());
    let total = |suffix: &[ConstructionReport]| -> Result<(BigRational, Option<BigRational>)> {
        let mut delta = BigRational::zero();
        let mut bound = Some(BigRational::zero());
        for entry in suffix {
            let [chain] = entry.chains.as_slice() else {
                return Err(error(
                    RefusalCode::OperandNotNative,
                    "ambiguous native parent edge replacement volume",
                ));
            };
            delta += scalar(chain.signed_volume_change_mm3);
            bound = bound
                .zip(chain.signed_volume_error_bound_mm3)
                .map(|(sum, e)| sum + scalar(e));
        }
        Ok((delta, bound))
    };
    let (new, new_error) = total(new_suffix)?;
    let (old, old_error) = total(old_suffix)?;
    let measure = crate::edge_ops::curved_volume::measure;
    let chain = &mut report.chains[0];
    chain.signed_volume_change_mm3 = measure(&(new - old))?;
    chain.signed_volume_error_bound_mm3 = new_error
        .zip(old_error)
        .map(|(a, b)| measure(&(a + b)))
        .transpose()?;
    Ok(())
}
