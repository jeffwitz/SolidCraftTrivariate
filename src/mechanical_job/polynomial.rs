//! Independent polynomial Q2 displacement on strictly regular, replayed native geometry.
mod space;
use self::space::{index, Cell, Result, Space};
use super::{cross, finite, n, norm, numbers, text, vector};
use crate::{
    adaptive_package::parse_refinement_plan,
    analysis_space::face_axes,
    constrained_elasticity::solve_constrained,
    constraint_system::{resolve, Ratio},
    elasticity::{gauss, isotropic_lame, Vector},
    extracted_space::assemble_sampled,
    inherited_space::val,
    json::{object, Json},
    nurbs_body::NurbsBody,
    section_patches::NativeFeature,
};
use std::collections::{BTreeMap, BTreeSet};

type Side = (usize, usize, bool);

fn select(body: &NurbsBody, space: &Space, selector: &Json) -> Result<Vec<Side>> {
    let (feature, plane) = super::selector_parts(selector)?;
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
        if face_axes(s.axis).map(|a| space.domains[patch][a]) != s.domain {
            return Err("partial boundary selection requires a restricted analysis view");
        }
        matched.insert((patch, s.axis, s.upper));
    }
    if matched.is_empty() {
        return Err("empty mechanical face selection");
    }
    Ok(matched.into_iter().collect())
}

fn boundary_cells(space: &Space, (patch, axis, upper): Side) -> impl Iterator<Item = &Cell> {
    let k = usize::from(upper);
    space.cells.iter().filter(move |cell| {
        cell.patch == patch && cell.domain[axis][k] == space.domains[patch][axis][k]
    })
}

fn supports(body: &NurbsBody, space: &Space, entries: &Json) -> Result<[BTreeSet<usize>; 3]> {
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
        for side in select(body, space, entry.field("select")?)? {
            faces.entry(side).or_default().extend(&components);
            for cell in boundary_cells(space, side) {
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
    }
    let mounted: BTreeSet<_> = faces
        .iter()
        .filter(|(_, cs)| cs.len() == 3)
        .map(|(s, _)| space.components[s.0])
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
) -> Result<Vec<f64>> {
    let q = gauss(order)?;
    let mut f = vec![0.; space.ndof * 3];
    for entry in entries.items()? {
        entry.keys(&["select", "vector_mpa"])?;
        let traction = vector(entry.field("vector_mpa")?)?;
        for side in select(body, space, entry.field("select")?)? {
            let [a, b] = face_axes(side.1);
            for cell in boundary_cells(space, side) {
                for &(s, ws) in &q {
                    for &(t, wt) in &q {
                        let mut uvw = [0.; 3];
                        uvw[side.1] = f64::from(side.2);
                        uvw[a] = s;
                        uvw[b] = t;
                        let (g, basis) = cell.sample(uvw)?;
                        let area =
                            ws * wt * norm(cross(g.jacobian_columns[a], g.jacobian_columns[b]));
                        for (&dof, v) in basis.dofs.iter().zip(basis.values) {
                            for c in 0..3 {
                                f[3 * dof + c] += v * area * traction[c];
                            }
                        }
                    }
                }
            }
        }
    }
    Ok(f)
}

fn cell_output(cell: &Cell, body: &NurbsBody, u: &[f64]) -> Json {
    object([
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
    ])
}

fn solve(body: &NurbsBody, job: &Json) -> Result<Json> {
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
    body.validate_interface_orientation()?;
    let space = space::build(body)?;
    if !plan.steps.is_empty() || space.cells.len() > plan.max_cells {
        return Err("independent field requires an unrefined plan within the cell budget");
    }
    let fixed = supports(body, &space, job.field("supports")?)?;
    let force = boundary_force(body, &space, job.field("loads")?, order)?;
    let lifts = fixed.each_ref().map(|ids| {
        resolve(
            space.ndof,
            &[],
            &ids.iter().map(|&i| (i, Ratio::zero())).collect::<Vec<_>>(),
        )
    });
    let [x, y, z] = lifts;
    let lifts = [x?, y?, z?];
    let assembly = assemble_sampled(
        space.ndof,
        space.cells.len(),
        lambda,
        mu,
        order,
        |i, p| space.cells[i].sample(p),
        |_| [0.; 3],
    )?;
    let solution = solve_constrained(&assembly.stiffness, lifts.each_ref(), &force, 1e-12, 20000)?;
    let u = &solution.displacement_mm;
    let residual = assembly.stiffness.equilibrium_residual(u, &force)?;
    let applied: Vector = [0, 1, 2].map(|c| force[c..].iter().step_by(3).sum());
    let reactions: Vector = [0, 1, 2].map(|c| fixed[c].iter().map(|d| -residual[3 * d + c]).sum());
    Ok(object([
        ("engine", text("rust")),
        ("field_basis", text("polynomial_Q2_C0")),
        ("q", n(order)),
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
                    .map(|c| cell_output(c, body, u))
                    .collect(),
            ),
        ),
    ]))
}

/// Reconstruct the native definition and certify every geometric span before analysis.
pub fn solve_polynomial_native(feature: &Json, job: &Json) -> Result<Json> {
    let certified = NativeFeature::from_json(feature)?.regular_analysis_parents()?;
    solve(&certified, job)
}

#[cfg(test)]
mod tests;
