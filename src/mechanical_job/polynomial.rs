//! Independent polynomial Q2 displacement on replayed native geometry with certified span admission.
mod continuity;
mod refinement;
mod space;
mod thb;
use self::space::{index, Cell, Result, Space};
use super::{cross, finite, n, norm, numbers, text, vector};
use crate::{
    adaptive_package::parse_refinement_plan,
    analysis_space::face_axes,
    constrained_elasticity::solve_constrained,
    constraint_system::{resolve, Ratio},
    elasticity::{gauss, isotropic_lame, Vector},
    extracted_space::{assemble_sampled_weighted, quadrature::cell_points},
    inherited_space::val,
    json::{object, Json},
    nurbs_body::NurbsBody,
    section_patches::NativeFeature,
};
use std::collections::{BTreeMap, BTreeSet};

type Side = (usize, usize, bool);

fn select(body: &NurbsBody, space: &Space, selector: &Json, partial: bool) -> Result<Vec<Side>> {
    let (feature, plane) = super::selector_parts(selector)?;
    if let Some((axis, _)) = plane {
        if space
            .cells
            .first()
            .and_then(|c| c.layers.as_ref())
            .is_some_and(|layers| layers.iter().any(|l| !l.unchanged(axis)))
        {
            return Err("composed geometry moves selector axis; use a feature selection");
        }
    }
    let mut matched = BTreeSet::new();
    for r in &body.boundary_regions {
        if feature != "*" && r.feature != feature {
            continue;
        }
        let s = &r.region;
        let patch = body
            .parents
            .iter()
            .position(|p| p.id == s.parent_id)
            .ok_or("missing native selection parent")?;
        let p = &body.parents[patch];
        if let Some((axis, value)) = plane {
            let end = if s.upper { p.shape[s.axis] - 1 } else { 0 };
            if !p
                .controls
                .iter()
                .enumerate()
                .filter(|(i, _)| {
                    [
                        i / (p.shape[1] * p.shape[2]),
                        i / p.shape[2] % p.shape[1],
                        i % p.shape[2],
                    ][s.axis]
                        == end
                })
                .all(|(_, h)| i128::from(h[axis]) == value * i128::from(h[3]))
            {
                continue;
            }
        }
        let axes = face_axes(s.axis);
        if !partial && axes.map(|a| space.domains[patch][a]) != s.domain {
            return Err("partial boundary selection requires a restricted analysis view");
        }
        let end = usize::from(s.upper);
        for (i, cell) in space.cells.iter().enumerate() {
            if cell.patch != patch || cell.domain[s.axis][end] != space.domains[patch][s.axis][end]
            {
                continue;
            }
            use crate::nurbs_volume::rational as q;
            let tangents = axes.map(|a| cell.domain[a]);
            if (0..2).any(|k| {
                q(tangents[k][1]) <= q(s.domain[k][0]) || q(s.domain[k][1]) <= q(tangents[k][0])
            }) {
                continue;
            }
            if (0..2).any(|k| {
                q(tangents[k][0]) < q(s.domain[k][0]) || q(tangents[k][1]) > q(s.domain[k][1])
            }) {
                return Err("selected boundary crosses an analysis cell interior");
            }
            matched.insert((i, s.axis, s.upper));
        }
    }
    if matched.is_empty() {
        return Err("empty mechanical face selection");
    }
    Ok(matched.into_iter().collect())
}

fn supports(
    body: &NurbsBody,
    space: &Space,
    entries: &Json,
    partial: bool,
) -> Result<[BTreeSet<usize>; 3]> {
    let mut fixed: [BTreeSet<_>; 3] = Default::default();
    let mut faces: BTreeMap<Side, BTreeSet<usize>> = BTreeMap::new();
    for entry in entries.items()? {
        entry.keys(&["components", "select"])?;
        let components = entry
            .field("components")?
            .items()?
            .iter()
            .map(Json::number::<usize>)
            .collect::<Result<BTreeSet<_>>>()?;
        if components.is_empty() || components.last().is_some_and(|&a| a >= 3) {
            return Err("invalid support components");
        }
        for side in select(body, space, entry.field("select")?, partial)? {
            faces.entry(side).or_default().extend(&components);
            let cell = &space.cells[side.0];
            for (_, dof) in cell
                .dofs
                .iter()
                .enumerate()
                .filter(|(n, _)| index(*n)[side.1] == 2 * usize::from(side.2))
            {
                for &c in &components {
                    fixed[c].insert(*dof);
                }
            }
        }
    }
    let mounted: BTreeSet<_> = faces
        .iter()
        .filter(|(_, cs)| cs.len() == 3)
        .map(|(s, _)| space.components[space.cells[s.0].patch])
        .collect();
    if space.components.iter().any(|c| !mounted.contains(c)) {
        return Err("polynomial C0 requires a clamped side on each connected component");
    }
    Ok(fixed)
}

fn boundary_force(
    body: &NurbsBody,
    space: &Space,
    entries: &Json,
    order: usize,
    partial: bool,
    field: fn(Vector, Vector) -> Vector,
) -> Result<Vec<f64>> {
    let q = gauss(order)?;
    let mut f = vec![0.; space.ndof * 3];
    for entry in entries.items()? {
        entry.keys(&["select", "vector_mpa"])?;
        let traction = vector(entry.field("vector_mpa")?)?;
        for side in select(body, space, entry.field("select")?, partial)? {
            let [a, b] = face_axes(side.1);
            let cell = &space.cells[side.0];
            for &(s, ws) in &q {
                for &(t, wt) in &q {
                    let mut uvw = [0.; 3];
                    uvw[side.1] = f64::from(side.2);
                    uvw[a] = s;
                    uvw[b] = t;
                    let (g, basis) = cell.sample(uvw)?;
                    let traction = field(g.position, traction);
                    let area = ws * wt * norm(cross(g.jacobian_columns[a], g.jacobian_columns[b]));
                    for (&dof, v) in basis.dofs.iter().zip(basis.values) {
                        for c in 0..3 {
                            f[3 * dof + c] += v * area * traction[c];
                        }
                    }
                }
            }
        }
    }
    Ok(f)
}

fn cell_output(
    cell: &Cell,
    body: &NurbsBody,
    u: &[f64],
    certified: bool,
    diagnostic: bool,
    lambda: f64,
    mu: f64,
) -> Result<Json> {
    let mut result = object([
        ("patch", n(cell.patch)),
        ("native_parent_id", text(&body.parents[cell.patch].id)),
        (
            "domain",
            Json::Array(cell.domain.map(|s| numbers(s.map(val))).into()),
        ),
        (
            "u_mm",
            Json::Array(
                cell.dofs
                    .map(|d| numbers(u[3 * d..3 * d + 3].iter()))
                    .into(),
            ),
        ),
    ]);
    if !certified {
        return Ok(result);
    }
    if let Json::Object(fields) = &mut result {
        #[cfg(test)]
        if let Some(w) = &cell.shaft_weights {
            fields.insert("probe_weights".into(), numbers(w.map(val)));
        }
        if !cell.sectors.is_empty() {
            fields.insert(
                "singular_corners".into(),
                Json::Array(
                    cell.sectors
                        .iter()
                        .map(|c| Json::Array(c.upper.map(Json::Bool).into()))
                        .collect(),
                ),
            );
        }
        if let Some(vertex) = cell.vertex {
            fields.insert(
                "singular_vertex".into(),
                Json::Array(vertex.map(Json::Bool).into()),
            );
        }
        if diagnostic {
            fields.insert("scalar_dofs".into(), numbers(cell.dofs));
            let mut interior = Vec::new();
            let q = gauss(2)?;
            for &(a, _) in &q {
                for &(b, _) in &q {
                    for &(c, _) in &q {
                        let uvw = [a, b, c];
                        let (geom, basis) = cell.sample(uvw)?;
                        let stress = crate::stress::stress_from_basis(
                            &basis.dofs,
                            &basis.physical_gradients,
                            u,
                            lambda,
                            mu,
                        );
                        interior.push(object([
                            ("uvw", numbers(uvw)),
                            ("xyz_mm", numbers(geom.position)),
                            ("stress_mpa", numbers(stress.iter().flatten())),
                        ]));
                    }
                }
            }
            fields.insert("interior_samples".into(), Json::Array(interior));
        }
        fields.insert(
            "rails".into(),
            Json::Array(
                cell.rails
                    .iter()
                    .map(|rail| {
                        Json::Array(
                            rail.iter()
                                .map(|(axis, upper)| Json::Array(vec![n(axis), Json::Bool(*upper)]))
                                .collect(),
                        )
                    })
                    .collect(),
            ),
        );
    }
    Ok(result)
}

#[cfg(test)]
fn solve(body: &NurbsBody, job: &Json) -> Result<Json> {
    solve_body(body, job, None, false, 0)
}

fn solve_body(
    body: &NurbsBody,
    job: &Json,
    rule: Option<SingularQuadrature>,
    diagnostic: bool,
    h_level: usize,
) -> Result<Json> {
    run_body(
        body,
        job,
        rule,
        diagnostic,
        refinement::factor(h_level)?,
        false,
    )
}

fn run_body(
    body: &NurbsBody,
    job: &Json,
    rule: Option<SingularQuadrature>,
    diagnostic: bool,
    steps: usize,
    auto: bool,
) -> Result<Json> {
    run_profile(body, job, rule, diagnostic, steps, auto, None)
}

/// Experimental two-level THB solve, targeting free vector coefficients.
pub fn solve_certified_thb(
    feature: &Json,
    job: &Json,
    rule: SingularQuadrature,
    steps: usize,
    focus: Vector,
    target: usize,
) -> Result<Json> {
    let body = NativeFeature::from_json(feature)?.replayed_analysis_parents()?;
    run_profile(
        &body,
        job,
        Some(rule),
        false,
        steps,
        false,
        Some((focus, target)),
    )
}

fn run_profile(
    body: &NurbsBody,
    job: &Json,
    rule: Option<SingularQuadrature>,
    diagnostic: bool,
    steps: usize,
    auto: bool,
    local: Option<(Vector, usize)>,
) -> Result<Json> {
    run_loaded(
        body,
        job,
        rule,
        diagnostic,
        steps,
        auto,
        local,
        |_, v| v,
        #[cfg(test)]
        false,
    )
}

// Private spatial traction hook for exact-field verification. Public jobs
// continue to apply their prescribed constant vector without modification.
fn run_loaded(
    body: &NurbsBody,
    job: &Json,
    rule: Option<SingularQuadrature>,
    diagnostic: bool,
    steps: usize,
    auto: bool,
    local: Option<(Vector, usize)>,
    field: fn(Vector, Vector) -> Vector,
    #[cfg(test)] rational: bool,
) -> Result<Json> {
    run_geometry(
        None,
        body,
        job,
        rule,
        diagnostic,
        steps,
        auto,
        local,
        field,
        crate::tolerance::POLYNOMIAL_RESIDUAL,
        #[cfg(test)]
        rational.then_some(shaft_weights::attach),
    )
}

/// Experimental h0 solve in the transported physical geometry.
pub fn solve_composed_body(
    model: &crate::volume_composition::ComposedBody<'_>,
    job: &Json,
) -> Result<Json> {
    let mut result = run_geometry(
        Some(&model.layers),
        model.source,
        job,
        Some(SingularQuadrature::Auto),
        false,
        1,
        false,
        None,
        |_, v| v,
        crate::tolerance::POLYNOMIAL_RESIDUAL,
        #[cfg(test)]
        None,
    )?;
    if let Json::Object(fields) = &mut result {
        fields.insert("engine".into(), text("rust-composed"));
        fields.insert("envelope_count".into(), n(model.layers.len()));
    }
    Ok(result)
}

fn run_geometry(
    layers: Option<&std::sync::Arc<[crate::volume_composition::Envelope]>>,
    body: &NurbsBody,
    job: &Json,
    rule: Option<SingularQuadrature>,
    diagnostic: bool,
    steps: usize,
    auto: bool,
    local: Option<(Vector, usize)>,
    field: fn(Vector, Vector) -> Vector,
    target_residual: f64,
    #[cfg(test)] attach: Option<fn(&NurbsBody, &mut Space) -> Result<Vec<Ratio>>>,
) -> Result<Json> {
    job.keys(&[
        "schema",
        "material",
        "formulation",
        "order",
        "plan",
        "supports",
        "loads",
    ])?;
    if job.field("schema")?.text()? != "solidcraft_mechanical_job_v1"
        || job.field("formulation")?.text()? != "displacement"
    {
        return Err("expected v1 displacement mechanical job");
    }
    let material = job.field("material")?;
    material.keys(&["young_mpa", "poisson"])?;
    let (lambda, mu) = isotropic_lame(
        finite(material.field("young_mpa")?)?,
        finite(material.field("poisson")?)?,
    )?;
    let order = job.field("order")?.number::<usize>()?;
    let plan = parse_refinement_plan(job.field("plan")?)?;
    if !plan.steps.is_empty() {
        return Err("certified polynomial field currently requires no adaptive plan steps");
    }
    body.validate_interface_orientation()?;
    let mut space = if rule.is_some() {
        space::build_space(body, Some(plan.max_cells), steps)?
    } else {
        space::build(body)?
    };
    if let Some(chain) = layers {
        for cell in &mut space.cells {
            cell.layers = Some(chain.clone());
        }
    }
    if space.cells.len() > plan.max_cells {
        return Err("independent field exceeds the certified cell budget");
    }
    #[cfg(test)]
    let (space, weights) = {
        let mut space = space;
        let weights = attach.map(|apply| apply(body, &mut space)).transpose()?;
        (space, weights)
    };
    let fixed = supports(body, &space, job.field("supports")?, rule.is_some())?;
    let force = boundary_force(
        body,
        &space,
        job.field("loads")?,
        order,
        rule.is_some(),
        field,
    )?;

    let continuity = auto
        .then(|| {
            #[cfg(test)]
            if attach.is_some()
                && std::env::var_os("SCT_TRACE_OPERATOR").is_some()
                && std::env::var_os("SCT_TRACE_FLOAT").is_some()
            {
                if fixed[0] != fixed[1] || fixed[1] != fixed[2] {
                    return Err("trace trial requires a full clamp");
                }
                return continuity::with_clamp(body, &space, fixed[0].iter().copied());
            }
            continuity::plan(body, &space)
        })
        .transpose()?;
    let hierarchy = local
        .map(|(focus, target)| thb::build(&space, steps, focus, target, &fixed))
        .transpose()?;
    let lifts = fixed.each_ref().map(|ids| {
        let values = ids.iter().map(|&i| (i, Ratio::zero())).collect::<Vec<_>>();
        if let Some(h) = &hierarchy {
            return crate::constraint_system::impose_on_lift(&h.lift, &values);
        }
        match &continuity {
            Some(p) => continuity::nodal(
                &space,
                crate::constraint_system::impose_on_lift(&p.lift, &values)?,
            ),
            None => resolve(space.ndof, &[], &values),
        }
    });
    let [x, y, z] = lifts;
    let lifts = [x?, y?, z?];
    #[cfg(test)]
    let lifts = {
        let mut lifts = lifts;
        if let Some(w) = weights.as_ref().filter(|_| auto || local.is_some()) {
            // Constraints act on the numerator. The assembly and export
            // use physical nodal values, hence divide each lift row by W.
            for lift in &mut lifts {
                for line in &mut lift.lines {
                    for (_, x) in &mut line.terms {
                        *x = x.checked_div(w[line.dof]).or_else(|_| {
                            use crate::nurbs_volume::rational;
                            if w[line.dof] == Ratio::zero() {
                                return Err("zero field denominator");
                            }
                            continuity::packed_ratio(&(rational(*x) / rational(w[line.dof])))
                        })?;
                    }
                    line.offset = line.offset.checked_div(w[line.dof])?;
                }
            }
        }
        lifts
    };
    if let Some(h) = &hierarchy {
        if lifts.iter().map(|l| l.free_roots.len()).sum::<usize>() != h.predicted {
            return Err("THB support dimension mismatch");
        }
    }
    let mut graded_cells = 0usize;
    let mut volume_quadrature_points = 0usize;
    let mut volume_integration_subcells = 0usize;
    let assembly = assemble_sampled_weighted(
        space.ndof,
        space.cells.len(),
        lambda,
        mu,
        order,
        |i, gauss| {
            let points = if matches!(
                rule,
                Some(SingularQuadrature::Auto | SingularQuadrature::Graded)
            ) && !space.cells[i].sectors.is_empty()
            {
                crate::extracted_space::quadrature::sector_points(gauss, &space.cells[i].sectors)?
            } else if let (
                Some(SingularQuadrature::Auto | SingularQuadrature::Graded),
                Some(vertex),
            ) = (rule, space.cells[i].vertex)
            {
                crate::extracted_space::quadrature::vertex_points(gauss, vertex)?
            } else {
                cell_points(
                    gauss,
                    if matches!(
                        rule,
                        Some(SingularQuadrature::Auto | SingularQuadrature::Graded)
                    ) {
                        &space.cells[i].rails
                    } else {
                        &[]
                    },
                )?
            };
            let points = if rule == Some(SingularQuadrature::Graded) {
                if let Some((axis, upper, depth)) = space.cells[i].grading()? {
                    graded_cells += 1;
                    crate::extracted_space::quadrature::graded_axis(&points, axis, upper, depth)?
                } else {
                    points
                }
            } else {
                points
            };
            // Every tensor box or Duffy prism contributes one q-by-q-by-q rule.
            volume_quadrature_points += points.len();
            volume_integration_subcells += points.len() / gauss.len().pow(3);
            Ok(points)
        },
        |i, p| space.cells[i].sample(p),
        |_| [0.; 3],
    )?;
    #[cfg(test)]
    if attach.is_some() && std::env::var_os("SCT_TRACE_OPERATOR").is_some() {
        let k = &assembly.stiffness;
        let zeros = vec![0.; space.ndof * 3];
        let mut cells = Vec::new();
        for c in &space.cells {
            let mut cell = cell_output(c, body, &zeros, true, false, lambda, mu)?;
            if let Json::Object(fields) = &mut cell {
                fields.insert("scalar_dofs".into(), numbers(c.dofs));
            }
            cells.push(cell);
        }
        return Ok(object([
            (
                "fixed",
                Json::Array(fixed.iter().map(|ids| numbers(ids.iter())).collect()),
            ),
            ("sampled_cells", Json::Array(cells)),
            (
                "base_pairs",
                Json::Array(
                    continuity
                        .as_ref()
                        .unwrap()
                        .pairs
                        .iter()
                        .map(|p| numbers(p))
                        .collect(),
                ),
            ),
            (
                "basis",
                Json::Array(
                    lifts[0]
                        .lines
                        .iter()
                        .map(|l| {
                            Json::Array(
                                l.terms
                                    .iter()
                                    .map(|&(i, r)| Json::Array(vec![n(i), n(val(r))]))
                                    .collect(),
                            )
                        })
                        .collect(),
                ),
            ),
            ("offsets", numbers(k.offsets.iter())),
            ("columns", numbers(k.columns.iter())),
            (
                "blocks",
                Json::Array(
                    k.values
                        .iter()
                        .map(|m| numbers(m.iter().flatten()))
                        .collect(),
                ),
            ),
            ("nodal_load_n", numbers(force.iter())),
        ]));
    }
    let solution = solve_constrained(
        &assembly.stiffness,
        lifts.each_ref(),
        &force,
        target_residual,
        20000,
    )?;
    let u = &solution.displacement_mm;
    let residual = assembly.stiffness.equilibrium_residual(u, &force)?;
    let applied: Vector = [0, 1, 2].map(|c| force[c..].iter().step_by(3).sum());
    let reactions: Vector = [0, 1, 2].map(|c| {
        if continuity.is_some() || hierarchy.is_some() {
            // Work against a rigid translation. Internal constraint forces cancel.
            -residual[c..].iter().step_by(3).sum::<f64>()
        } else {
            fixed[c].iter().map(|d| -residual[3 * d + c]).sum()
        }
    });
    let mut result = object([
        ("engine", text("rust")),
        ("field_basis", text("polynomial_Q2_C0")),
        ("analysis_subdivisions", n(steps)),
        (
            "analysis_refinement",
            text(if steps == 1 {
                "none"
            } else {
                "exact_uniform_bezier_restriction"
            }),
        ),
        ("q", n(order)),
        ("volume_quadrature_points", n(volume_quadrature_points)),
        (
            "volume_integration_subcells",
            n(volume_integration_subcells),
        ),
        ("cells", n(space.cells.len())),
        ("parents", n(body.parents.len())),
        ("scalar_dofs", n(space.ndof)),
        ("vector_dofs", n(3 * space.ndof)),
        ("free_dofs", n(solution.reduced_values.len())),
        ("strain_energy_n_mm", n(solution.strain_energy_n_mm)),
        ("relative_residual", n(solution.relative_residual)),
        (
            "compliance_n_mm",
            n(force.iter().zip(u).map(|(a, b)| a * b).sum::<f64>()),
        ),
        (
            "integrated_volume_mm3",
            n(assembly.stiffness.integrated_volume),
        ),
        ("applied_force_n", numbers(applied)),
        ("reaction_force_n", numbers(reactions)),
        (
            "sampled_cells",
            Json::Array(
                space
                    .cells
                    .iter()
                    .map(|c| cell_output(c, body, u, rule.is_some(), diagnostic, lambda, mu))
                    .collect::<Result<Vec<_>>>()?,
            ),
        ),
    ]);
    if steps.is_power_of_two() {
        if let Json::Object(fields) = &mut result {
            fields.insert("analysis_h_level".into(), n(steps.ilog2()));
        }
    }
    if rule.is_none() {
        return Ok(result);
    }
    if let Json::Object(fields) = &mut result {
        if rule == Some(SingularQuadrature::Graded) {
            fields.insert("graded_cells".into(), n(graded_cells));
        }
        fields.insert(
            "quadrature".into(),
            text(if rule == Some(SingularQuadrature::Graded) {
                "certified-graded"
            } else if rule == Some(SingularQuadrature::Auto) {
                "certified-auto"
            } else {
                "tensor"
            }),
        );
        if let Some(h) = hierarchy {
            fields.insert("field_basis".into(), text("polynomial_Q2_THB"));
            fields.insert("independent_scalar_dofs".into(), n(h.lift.free_roots.len()));
            fields.insert("thb_fine".into(), n(h.fine));
            fields.insert("thb_marked".into(), n(h.marked));
            fields.insert("thb_radius_nm".into(), n(h.radius_nm as usize));
        }
        if let Some(p) = continuity {
            fields.insert("continuity".into(), text("auto"));
            fields.insert(
                "c1_cell_pairs".into(),
                Json::Array(p.pairs.into_iter().map(numbers).collect()),
            );
            fields.insert("c1_faces".into(), n(p.matched));
            fields.insert("c1_interparent_faces".into(), n(p.inter));
            fields.insert("c0_only_faces".into(), n(p.total - p.matched));
            fields.insert("independent_scalar_dofs".into(), n(p.lift.free_roots.len()));
            if p.matched > 0 {
                fields.insert("field_basis".into(), text("polynomial_Q2_selective_C1"));
            }
        }
        #[cfg(test)]
        if attach.is_some() {
            fields.insert("field_basis".into(), text("experimental_rational_Q2"));
        }
        if diagnostic {
            let k = &assembly.stiffness;
            fields.insert(
                "stiffness".into(),
                object([
                    ("offsets", numbers(k.offsets.iter())),
                    ("columns", numbers(k.columns.iter())),
                    (
                        "blocks",
                        Json::Array(
                            k.values
                                .iter()
                                .map(|m| numbers(m.iter().flatten()))
                                .collect(),
                        ),
                    ),
                ]),
            );
            fields.insert("nodal_load_n".into(), numbers(force.iter()));
        }
    }
    Ok(result)
}

/// Volume integration policy for certified simple boundary rails.
#[derive(Clone, Copy, PartialEq, Eq)]
pub enum SingularQuadrature {
    Auto,
    Graded,
    Tensor,
}

pub fn solve_certified_polynomial_native(
    feature: &Json,
    job: &Json,
    rule: SingularQuadrature,
    diagnostic: bool,
) -> Result<Json> {
    solve_certified_polynomial_native_at_h_level(feature, job, rule, 0, diagnostic)
}

/// Run the certified field on an already reconstructed native atlas.
/// The caller is responsible for global material coverage and non-overlap.
/// No construction history is inferred or replayed.
pub fn solve_certified_body(body: &NurbsBody, job: &Json) -> Result<Json> {
    body.validate_structure()?;
    body.validate_interface_orientation()?;
    solve_body(body, job, Some(SingularQuadrature::Auto), false, 0)
}

/// Solve with an exact uniform h refinement of the temporary native support.
/// The replayed persistent definition is never changed by this operation.
pub fn solve_certified_polynomial_native_at_h_level(
    feature: &Json,
    job: &Json,
    rule: SingularQuadrature,
    h_level: usize,
    diagnostic: bool,
) -> Result<Json> {
    let body = NativeFeature::from_json(feature)?.replayed_analysis_parents()?;
    solve_body(&body, job, Some(rule), diagnostic, h_level)
}

/// Reconstruct the native definition and certify every geometric span before analysis.
pub fn solve_polynomial_native(feature: &Json, job: &Json) -> Result<Json> {
    let certified = NativeFeature::from_json(feature)?.regular_analysis_parents()?;
    solve_body(&certified, job, None, false, 0)
}

#[cfg(test)]
mod tests;

/// Match physical gradients only on faces with certified compatible inward jets.
pub fn solve_certified_auto_continuity(
    feature: &Json,
    job: &Json,
    rule: SingularQuadrature,
    h_level: usize,
    diagnostic: bool,
) -> Result<Json> {
    let body = NativeFeature::from_json(feature)?.replayed_analysis_parents()?;
    run_body(
        &body,
        job,
        Some(rule),
        diagnostic,
        refinement::factor(h_level)?,
        true,
    )
}

/// Uniform integer subdivision on each axis, independent of the continuity choice.
pub fn solve_certified_subdivisions(
    feature: &Json,
    job: &Json,
    rule: SingularQuadrature,
    steps: usize,
    diagnostic: bool,
    auto: bool,
) -> Result<Json> {
    let body = NativeFeature::from_json(feature)?.replayed_analysis_parents()?;
    run_body(&body, job, Some(rule), diagnostic, steps, auto)
}

#[cfg(test)]
#[path = "../../tests/references/shaft_exact.rs"]
mod shaft_exact;

#[cfg(test)]
#[path = "../../tests/references/local_weight_probe.rs"]
mod local_weight_probe;
#[cfg(test)]
#[path = "../../tests/references/shaft_weights.rs"]
mod shaft_weights;

/// Interactive certified selective continuity.
pub fn solve_desktop_auto(
    feature: &Json,
    job: &Json,
    rule: SingularQuadrature,
    h_level: usize,
    diagnostic: bool,
) -> Result<Json> {
    run_desktop(feature, job, rule, h_level, diagnostic, true)
}

/// Interactive uniform C0 profile. Keep the requested and measured residuals together.
pub fn solve_desktop_polynomial(
    feature: &Json,
    job: &Json,
    rule: SingularQuadrature,
    h_level: usize,
    diagnostic: bool,
) -> Result<Json> {
    run_desktop(feature, job, rule, h_level, diagnostic, false)
}
fn run_desktop(
    feature: &Json,
    job: &Json,
    rule: SingularQuadrature,
    h_level: usize,
    diagnostic: bool,
    auto: bool,
) -> Result<Json> {
    let body = NativeFeature::from_json(feature)?.replayed_analysis_parents()?;
    let target = crate::tolerance::DESKTOP_RESIDUAL;
    let mut result = run_geometry(
        None,
        &body,
        job,
        Some(rule),
        diagnostic,
        refinement::factor(h_level)?,
        auto,
        None,
        |_, v| v,
        target,
        #[cfg(test)]
        None,
    )?;
    if let Json::Object(fields) = &mut result {
        fields.insert("target_relative_residual".into(), n(target));
    }
    Ok(result)
}
