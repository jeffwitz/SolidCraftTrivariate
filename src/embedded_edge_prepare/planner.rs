use super::{prism::*, *};
use crate::{
    embedded_edge_templates as templates,
    exact::frame::{difference, PlanarFrame, Point3},
    nurbs_body::geometry::q,
};
use std::collections::{BTreeMap, BTreeSet};

#[derive(Clone, Debug)]
pub(crate) struct Fold {
    pub target: usize,
    pub cells: [String; 2],
    pub outer: [Point3; 3],
    pub inner: [Point3; 3],
    pub delta: Point3,
    pub owners: BTreeSet<String>,
}
pub(crate) struct Planned {
    pub cells: Vec<Cell>,
    pub targets: Vec<Target>,
    pub folds: Vec<Fold>,
    pub report: PreparationReport,
    reserved_ids: BTreeSet<String>,
    /// Includes copied support folds with no design-edge selection.
    protected_cells: BTreeSet<String>,
    axial_reused: BTreeSet<String>,
}

fn fan(cells: &[Cell], target: &Target) -> Result<Vec<Cell>> {
    let active = cells
        .iter()
        .filter_map(|cell| cell.corner(&target.key).map(|k| cell.rotate(k)))
        .collect::<Vec<_>>();
    if active.is_empty() {
        return Err(PreparationError::Template(
            "source design corner disappeared".into(),
        ));
    }
    let mut by_start = active
        .iter()
        .map(|c| (c.quad[1].clone(), c.clone()))
        .collect::<BTreeMap<_, _>>();
    if by_start.len() != active.len() {
        return Err(PreparationError::Template("branched material fan".into()));
    }
    let incoming = active.iter().map(|c| &c.quad[3]).collect::<BTreeSet<_>>();
    let starts = active
        .iter()
        .filter(|c| !incoming.contains(&c.quad[1]))
        .collect::<Vec<_>>();
    let [start] = starts.as_slice() else {
        return Err(PreparationError::Template(
            "material fan is not open".into(),
        ));
    };
    let mut at = start.quad[1].clone();
    let mut ordered = Vec::new();
    while let Some(cell) = by_start.remove(&at) {
        at = cell.quad[3].clone();
        ordered.push(cell);
    }
    if !by_start.is_empty()
        || ordered
            .iter()
            .any(|c| c.delta != ordered[0].delta || c.quad[0] != ordered[0].quad[0])
    {
        return Err(PreparationError::UnsupportedPrism(
            "fan cells need one common translational segment".into(),
        ));
    }
    Ok(ordered)
}

fn inherited(target: usize, fan: &[Cell]) -> Fold {
    Fold {
        target,
        cells: [fan[0].id.clone(), fan[1].id.clone()],
        outer: [
            fan[0].quad[1].clone(),
            fan[0].quad[0].clone(),
            fan[1].quad[3].clone(),
        ],
        inner: [
            fan[0].quad[2].clone(),
            fan[0].quad[3].clone(),
            fan[1].quad[2].clone(),
        ],
        delta: fan[0].delta.clone(),
        owners: fan.iter().flat_map(|c| c.owners.clone()).collect(),
    }
}

fn chart(fan: &[Cell]) -> Result<(PlanarFrame, Vec<templates::Quad>)> {
    let e = &fan[0].quad[0];
    let frame = PlanarFrame::new(
        e.clone(),
        difference(&fan[0].quad[1], e),
        difference(&fan[0].quad[2], e),
    )
    .map_err(|e| PreparationError::UnsupportedPrism(e.into()))?;
    let quads = fan
        .iter()
        .map(|c| {
            c.quad
                .iter()
                .map(|p| frame.coordinates(p))
                .collect::<std::result::Result<Vec<_>, _>>()?
                .try_into()
                .map_err(|_| "invalid source quad")
        })
        .collect::<std::result::Result<Vec<_>, _>>()
        .map_err(|e| PreparationError::UnsupportedPrism(e.into()))?;
    Ok((frame, quads))
}

fn template(
    fan: &[Cell],
    quads: &[templates::Quad],
    policy: &PreparationPolicy,
    all_four: bool,
    report: &mut PreparationReport,
) -> Result<templates::PreparedSection> {
    let result = if all_four {
        report.diamond_templates += 1;
        templates::prepare_t2(&quads[0], &q(policy.diamond_half_diagonal), &[])
    } else if fan.len() == 1 {
        report.single_corner_templates += 1;
        templates::prepare_t1(
            &quads[0],
            0,
            &q(policy.single_corner_alpha),
            &q(policy.single_corner_beta),
            &[],
        )
    } else {
        report.collar_templates += 1;
        templates::prepare_collar(quads, &q(policy.collar_clearance_fraction), &[])
    };
    result.map_err(|e| PreparationError::Template(format!("{e:?}")))
}

fn target_at(targets: &[Target], key: &[Point3; 2]) -> Result<Option<usize>> {
    let matches = targets
        .iter()
        .enumerate()
        .filter(|(_, t)| t.key == *key)
        .map(|(i, _)| i)
        .collect::<Vec<_>>();
    match matches.as_slice() {
        [] => Ok(None),
        [index] => Ok(Some(*index)),
        _ => Err(PreparationError::Template(
            "ambiguous source design identity at a prepared corner".into(),
        )),
    }
}

fn fold_key(fan: &[Cell]) -> [Point3; 2] {
    edge_key(fan[0].quad[0].clone(), add(&fan[0].quad[0], &fan[0].delta))
}

impl Planned {
    pub(crate) fn is_protected(&self, id: &str) -> bool {
        self.protected_cells.contains(id)
    }
}

/// `fan_len` leading cells of each copy are the design edge's own fan; the
/// remaining ones are a prolongation along its boundary rays.
fn validate_copies(planned: &Planned, copies: &[Vec<Cell>], fan_len: usize) -> Result<()> {
    for copied in copies {
        if copied
            .iter()
            .any(|c| planned.protected_cells.contains(&c.id))
        {
            return Err(PreparationError::Template(
                "material fan overlaps an earlier active or support fold".into(),
            ));
        }
        if let Some(target) = target_at(&planned.targets, &fold_key(copied))? {
            let actual = fan(&planned.cells, &planned.targets[target])?;
            let ids = |cells: &[Cell]| cells.iter().map(|c| c.id.clone()).collect::<BTreeSet<_>>();
            if ids(&actual) != ids(&copied[..fan_len.min(copied.len())]) {
                return Err(PreparationError::UnsupportedPrism(
                    "copied preparation is not the complete material fan of its design edge".into(),
                ));
            }
        }
    }
    Ok(())
}

fn contains_other(planned: &Planned, copies: &[Vec<Cell>]) -> bool {
    copies.iter().any(|copied| {
        let current = fold_key(copied);
        copied.iter().any(|c| {
            planned
                .targets
                .iter()
                .any(|t| t.key != current && c.corner(&t.key).is_some())
        })
    })
}

fn all_four(planned: &Planned, copies: &[Vec<Cell>]) -> bool {
    copies[0].len() == 1
        && (0..4).all(|corner| {
            let mut selected = false;
            for copied in copies {
                let p = &copied[0].quad[corner];
                let key = edge_key(p.clone(), add(p, &copied[0].delta));
                if planned.targets.iter().any(|t| t.key == key) {
                    selected = true;
                    if planned
                        .cells
                        .iter()
                        .filter(|c| c.corner(&key).is_some())
                        .count()
                        != 1
                    {
                        return false;
                    }
                }
            }
            selected
        })
}

fn copy_inherited(planned: &mut Planned, copies: &[Vec<Cell>]) -> Result<()> {
    for copied in copies {
        planned
            .protected_cells
            .extend(copied.iter().map(|c| c.id.clone()));
        if let Some(target) = target_at(&planned.targets, &fold_key(copied))? {
            if planned.folds.iter().any(|f| f.target == target) {
                return Err(PreparationError::Template(
                    "duplicate prepared edge segment".into(),
                ));
            }
            planned.folds.push(inherited(target, copied));
            planned.report.inherited_fold_pairs += 1;
        }
    }
    Ok(())
}

fn copied_children(
    planned: &mut Planned,
    index: usize,
    copy: usize,
    fan: &[Cell],
    frame: &PlanarFrame,
    prepared: &templates::PreparedSection,
) -> Result<Vec<Cell>> {
    let translation = difference(&fan[0].quad[0], &frame.origin);
    let mut children = Vec::new();
    for (i, child) in prepared.cells.iter().enumerate() {
        let id = if copy == 0 {
            format!("prepared:{index}:{i}")
        } else {
            format!("prepared:{index}:axial:{copy}:{i}")
        };
        if !planned.reserved_ids.insert(id.clone()) {
            return Err(PreparationError::Assembly(
                "prepared child identity collides with existing source or construction cell".into(),
            ));
        }
        children.push(Cell {
            id,
            quad: child
                .quad
                .each_ref()
                .map(|p| add(&frame.point(p), &translation)),
            delta: fan[0].delta.clone(),
            owners: child
                .source_owners
                .iter()
                .flat_map(|&owner| fan[owner].owners.clone())
                .collect(),
            original: false,
        });
    }
    Ok(children)
}

fn copied_folds(
    planned: &mut Planned,
    children: &[Cell],
    fan: &[Cell],
    frame: &PlanarFrame,
    prepared: &templates::PreparedSection,
) -> Result<()> {
    let translation = difference(&fan[0].quad[0], &frame.origin);
    let point = |p: &templates::Point| add(&frame.point(p), &translation);
    for fold in &prepared.folds {
        let corner = point(&fold.corner);
        let key = edge_key(corner.clone(), add(&corner, &fan[0].delta));
        let cells = fold.cells.map(|i| children[i].id.clone());
        planned.protected_cells.extend(cells.iter().cloned());
        // A geometrically necessary support below a pocket is not a new
        // design crease. Keep its two cells independent during parent fusion.
        let Some(target) = target_at(&planned.targets, &key)? else {
            continue;
        };
        if planned.folds.iter().any(|f| f.target == target) {
            return Err(PreparationError::Template(
                "duplicate prepared edge segment".into(),
            ));
        }
        let owners = fold
            .cells
            .iter()
            .flat_map(|&i| children[i].owners.clone())
            .collect();
        planned.folds.push(Fold {
            target,
            cells,
            outer: fold.outer.each_ref().map(point),
            inner: fold.inner.each_ref().map(point),
            delta: fan[0].delta.clone(),
            owners,
        });
    }
    Ok(())
}

fn apply_copies(
    planned: &mut Planned,
    index: usize,
    copies: &[Vec<Cell>],
    frame: &PlanarFrame,
    prepared: &templates::PreparedSection,
) -> Result<()> {
    for (copy, fan) in copies.iter().enumerate() {
        let children = copied_children(planned, index, copy, fan, frame, prepared)?;
        copied_folds(planned, &children, fan, frame, prepared)?;
        let consumed = fan.iter().map(|c| c.id.as_str()).collect::<BTreeSet<_>>();
        planned.cells.retain(|c| !consumed.contains(c.id.as_str()));
        planned.cells.extend(children);
        if copy > 0 {
            planned.report.axial_template_copies += 1;
            planned
                .axial_reused
                .extend(fan.iter().flat_map(|c| c.owners.iter().cloned()));
        }
    }
    planned.report.axial_reused_source_cells = planned.axial_reused.len();
    Ok(())
}

fn prepare_target(
    planned: &mut Planned,
    index: usize,
    policy: &PreparationPolicy,
    columns: &super::axial::Columns,
) -> Result<()> {
    if planned.folds.iter().any(|f| f.target == index) {
        return Ok(());
    }
    let ordered = fan(&planned.cells, &planned.targets[index])?;
    let copies = columns.copies(&planned.cells, &ordered)?;
    validate_copies(planned, &copies, ordered.len())?;
    let all_four = all_four(planned, &copies);
    if !all_four && prepare_extended(planned, index, policy, columns, &ordered)? {
        return Ok(());
    }
    if ordered.len() == 2 && !contains_other(planned, &copies) {
        return copy_inherited(planned, &copies);
    }
    let (frame, quads) = chart(&ordered)?;
    let prepared = template(&ordered, &quads, policy, all_four, &mut planned.report)?;
    apply_copies(planned, index, &copies, &frame, &prepared)
}

/// Prolong the fan along straight boundary rays when one ray is much
/// shorter than the other (see `extension`), then build a free collar on the
/// prolonged region. Any obstruction keeps the previous route: `Ok(false)`.
fn prepare_extended(
    planned: &mut Planned,
    index: usize,
    policy: &PreparationPolicy,
    columns: &super::axial::Columns,
    ordered: &[Cell],
) -> Result<bool> {
    let extension = super::extension::cells(planned, ordered);
    if extension.is_empty() {
        return Ok(false);
    }
    let region: Vec<Cell> = ordered.iter().cloned().chain(extension).collect();
    let Ok(copies) = columns.copies(&planned.cells, &region) else {
        return Ok(false);
    };
    if validate_copies(planned, &copies, ordered.len()).is_err() || contains_other(planned, &copies)
    {
        return Ok(false);
    }
    let Ok((frame, quads)) = chart(&region) else {
        return Ok(false);
    };
    let Ok(prepared) = templates::prepare_extended_collar(
        &quads[..ordered.len()],
        &quads[ordered.len()..],
        &q(policy.collar_clearance_fraction),
        &[],
    ) else {
        return Ok(false);
    };
    planned.report.extended_collar_templates += 1;
    apply_copies(planned, index, &copies, &frame, &prepared)?;
    Ok(true)
}

pub(crate) fn prepare(
    source: &NurbsBody,
    census: &Json,
    model: &Json,
    policy: &PreparationPolicy,
) -> Result<Planned> {
    let targets = targets(census, model)?;
    let source_cells = source
        .parents
        .iter()
        .map(|p| (p.id.clone(), Cell::from_parent(p)))
        .collect::<BTreeMap<_, _>>();
    for target in &targets {
        for id in &target.owners {
            source_cells
                .get(id)
                .ok_or_else(|| PreparationError::InvalidOperand("missing fan cell".into()))?
                .as_ref()
                .map_err(|e| PreparationError::UnsupportedPrism(format!("{id}: {e}")))?;
        }
    }
    let cells = source_cells
        .into_values()
        .filter_map(std::result::Result::ok)
        .collect();
    let edge_count = targets
        .iter()
        .map(|t| (t.pair.clone(), t.piece))
        .collect::<BTreeSet<_>>()
        .len();
    let mut planned = Planned {
        cells,
        folds: Vec::new(),
        reserved_ids: source.parents.iter().map(|p| p.id.clone()).collect(),
        protected_cells: BTreeSet::new(),
        axial_reused: BTreeSet::new(),
        report: PreparationReport {
            source_parents: source.parents.len(),
            prepared_parents: 0,
            prepared_edges: edge_count,
            prepared_segments: targets.len(),
            single_corner_templates: 0,
            diamond_templates: 0,
            collar_templates: 0,
            extended_collar_templates: 0,
            inherited_fold_pairs: 0,
            axial_template_copies: 0,
            axial_reused_source_cells: 0,
            extracted_spans: 0,
            singular_set_empty: true,
        },
        targets,
    };
    let columns = super::axial::Columns::new(source);
    for i in 0..planned.targets.len() {
        prepare_target(&mut planned, i, policy, &columns)?;
    }
    for target in &planned.targets {
        if planned
            .cells
            .iter()
            .filter(|c| c.corner(&target.key).is_some())
            .count()
            != 2
        {
            return Err(PreparationError::Template(
                "prepared design-edge valence is not two".into(),
            ));
        }
    }
    Ok(planned)
}
