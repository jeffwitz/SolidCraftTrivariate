//! Finite design changes between compatible native cap revisions.
//! Addresses are parent, conforming cell and local unit coordinates.
//! No inverse Jacobian or interpolation of intermediate bodies is involved.
use crate::{
    constraint_system::Ratio,
    edge_ops::EdgeOperation,
    nurbs_body::NurbsBody,
    nurbs_interface::BoundaryRegion,
    nurbs_volume::{rational, BezierCellView},
    section_patches::{
        transport_atlas, EditEngine, NativeFeature, NativeOperation, PartitionChange,
    },
    Evaluation, RationalBezierMap,
};
use std::collections::BTreeMap;

type Result<T> = std::result::Result<T, &'static str>;
type Domain = [[Ratio; 2]; 3];
type Grid = BTreeMap<String, [BTreeMap<Ratio, Ratio>; 3]>;

/// Source is borrowed. The replayed feature can be installed after review.
pub struct RevisionTransport<'a> {
    source: &'a NativeFeature,
    target: NativeFeature,
    cells: Vec<TransportCell>,
    common: Option<CommonAtlas>,
}

struct CommonAtlas {
    variant: usize,
    bodies: [NurbsBody; 2],
}

fn common_atlas(
    source: &NativeFeature,
    target: &NativeFeature,
    budget: usize,
) -> Result<(Vec<TransportCell>, CommonAtlas)> {
    let mut variants = Vec::new();
    for feature in [source, target] {
        for edit in feature.edits() {
            if let EditEngine::SectionRebuild { variant, .. } = edit.engine {
                variants.push(variant);
            }
        }
    }
    variants.sort_unstable();
    variants.dedup();
    let mut reason = "no recorded common transport plan";
    for variant in variants {
        let attempt = transport_atlas([source, target], variant).and_then(|bodies| {
            let cells = pair(&bodies[0], &bodies[1], budget)?;
            Ok((cells, CommonAtlas { variant, bodies }))
        });
        match attempt {
            Ok(result) => return Ok(result),
            Err(e) => reason = e,
        }
    }
    Err(reason)
}

impl<'a> RevisionTransport<'a> {
    /// Replace a fillet or chamfer without changing its kind or selection.
    /// The cell budget applies separately to each revision.
    pub fn replace_cap(
        source: &'a NativeFeature,
        contour: &str,
        upper: bool,
        operation: EdgeOperation,
        budget: usize,
    ) -> Result<Self> {
        let index = source
            .cap_index(contour, upper)
            .ok_or("missing source cap treatment")?;
        let NativeOperation::CapTreatment {
            entities,
            operation: old,
            ..
        } = &source.edits()[index].operation
        else {
            return Err("unsupported cap operation");
        };
        if std::mem::discriminant(old) != std::mem::discriminant(&operation) {
            return Err("cap treatment kind changed");
        }
        let mut target = source.clone();
        let report = target.cap_edit_entities(contour, upper, operation, entities.clone())?;
        if report.index != index || source.edits().len() != target.edits().len() {
            return Err("cap replacement changed history layout");
        }
        let direct = [source, &target].iter().all(|f| {
            f.edits()[index..].iter().all(|e| {
                e.engine == EditEngine::NativeParentEdit
                    && e.partition_change == PartitionChange::Unchanged
            })
        });
        let (cells, common) = if direct {
            (pair(source.body(), target.body(), budget)?, None)
        } else {
            let (cells, atlas) = common_atlas(source, &target, budget)?;
            (cells, Some(atlas))
        };
        Ok(Self {
            source,
            target,
            cells,
            common,
        })
    }

    /// Recorded section plan used for temporary charts, or None for native addresses.
    pub fn common_variant(&self) -> Option<usize> {
        self.common.as_ref().map(|atlas| atlas.variant)
    }

    /// Resolve cell IDs and domains only against these two bodies. Temporary
    /// IDs can coincide with unrelated IDs in the persistent revisions.
    pub fn charts(&self) -> [&NurbsBody; 2] {
        match &self.common {
            Some(atlas) => [&atlas.bodies[0], &atlas.bodies[1]],
            None => [self.source.body(), self.target.body()],
        }
    }

    pub fn source(&self) -> &NativeFeature {
        self.source
    }
    pub fn target(&self) -> &NativeFeature {
        &self.target
    }
    pub fn into_target(self) -> NativeFeature {
        self.target
    }
    pub fn cells(&self) -> &[TransportCell] {
        &self.cells
    }
}

/// A pair of exact restrictions, evaluated in binary64 on the same unit cube.
pub struct TransportCell {
    parent: String,
    domains: [Domain; 2],
    maps: [RationalBezierMap; 2],
}

/// All derivatives are with respect to the common local coordinates.
/// The difference is a design change, not an elastic displacement.
pub struct TransportSample {
    pub source: Evaluation,
    pub target: Evaluation,
    pub difference: Evaluation,
}

impl TransportCell {
    /// Parent in RevisionTransport::charts(), potentially temporary.
    pub fn parent_id(&self) -> &str {
        &self.parent
    }
    /// Original and revised intervals in their own parent coordinates.
    pub fn domains(&self) -> [Domain; 2] {
        self.domains
    }
    pub fn evaluate(&self, uvw: [f64; 3]) -> Result<TransportSample> {
        let [source, target] = &self.maps;
        let source = source
            .evaluate(uvw)
            .map_err(|_| "invalid source evaluation")?;
        let target = target
            .evaluate(uvw)
            .map_err(|_| "invalid target evaluation")?;
        let delta = |a: [f64; 3], b: [f64; 3]| [0, 1, 2].map(|i| b[i] - a[i]);
        Ok(TransportSample {
            source,
            target,
            difference: Evaluation {
                position: delta(source.position, target.position),
                jacobian_columns: [0, 1, 2]
                    .map(|i| delta(source.jacobian_columns[i], target.jacobian_columns[i])),
            },
        })
    }
}

fn map(cell: &BezierCellView) -> Result<RationalBezierMap> {
    RationalBezierMap::native_span(
        cell.block.degrees,
        cell.block
            .controls
            .iter()
            .map(|p| p.map(|x| x as f64))
            .collect(),
    )
    .map_err(|_| "invalid transport cell")
}

fn pair(a: &NurbsBody, b: &NurbsBody, budget: usize) -> Result<Vec<TransportCell>> {
    if !a.embedded_edges.is_empty() || !b.embedded_edges.is_empty() {
        return Err("embedded crease transport unsupported");
    }
    a.validate_interface_orientation()?;
    b.validate_interface_orientation()?;
    let extract = |body: &NurbsBody| {
        body.exact_conforming_cells(budget)
            .map_err(|_| "transport requires exact conforming restrictions within budget")
    };
    let (left, right) = (extract(a)?, extract(b)?);
    if left.len() != right.len() || left.is_empty() {
        return Err("transport cell count changed");
    }
    let mut grid = Grid::new();
    let mut cells = Vec::with_capacity(left.len());
    // Extraction orders by parent and then increasing tensor indices. Verify
    // the induced breakpoint bijection, not just equality of cell counts.
    for (x, y) in left.iter().zip(&right) {
        if x.parent_id != y.parent_id || x.block.degrees != y.block.degrees {
            return Err("transport chart changed");
        }
        let axes = grid.entry(x.parent_id.clone()).or_default();
        for (i, axis) in axes.iter_mut().enumerate() {
            for (s, t) in x.domain[i].into_iter().zip(y.domain[i]) {
                if axis.insert(s, t).is_some_and(|v| v != t) {
                    return Err("inconsistent transported cut");
                }
            }
        }
        if x.map_class()? != y.map_class()? {
            return Err("transport singular locus changed");
        }
        cells.push(TransportCell {
            parent: x.parent_id.clone(),
            domains: [x.domain, y.domain],
            maps: [map(x)?, map(y)?],
        });
    }
    check_grid(a, b, &grid)?;
    Ok(cells)
}

fn region(grid: &Grid, a: &BoundaryRegion, b: &BoundaryRegion) -> bool {
    if (a.axis, a.upper, &a.parent_id) != (b.axis, b.upper, &b.parent_id) {
        return false;
    }
    let Some(axes) = grid.get(&a.parent_id) else {
        return false;
    };
    (0..3)
        .filter(|&i| i != a.axis)
        .enumerate()
        .all(|(j, i)| (0..2).all(|k| axes[i].get(&a.domain[j][k]) == Some(&b.domain[j][k])))
}

fn check_grid(a: &NurbsBody, b: &NurbsBody, grid: &Grid) -> Result<()> {
    if a.parents.len() != b.parents.len()
        || a.interfaces.len() != b.interfaces.len()
        || a.boundary_regions.len() != b.boundary_regions.len()
    {
        return Err("transport topology changed");
    }
    for x in &a.parents {
        let y = b.parent(&x.id)?;
        let axes = grid.get(&x.id).ok_or("missing transport grid")?;
        for (i, axis) in axes.iter().enumerate() {
            // Ratio's derived ordering is structural. Sort numerically.
            let mut cuts: Vec<_> = axis
                .iter()
                .map(|(&s, &t)| (rational(s), rational(t)))
                .collect();
            cuts.sort();
            if cuts.windows(2).any(|p| p[0].1 >= p[1].1)
                || x.knots[i]
                    .iter()
                    .map(|s| axis.get(s))
                    .ne(y.knots[i].iter().map(Some))
            {
                return Err("transport knot correspondence failed");
            }
        }
    }
    // Both grids are closed under affine interface transport. Matching
    // endpoints and orientation pair every intermediate cut in order.
    for (x, y) in a.interfaces.iter().zip(&b.interfaces) {
        if x.orientation != y.orientation
            || !region(grid, &x.first, &y.first)
            || !region(grid, &x.second, &y.second)
        {
            return Err("transport interface changed");
        }
    }
    for (x, y) in a.boundary_regions.iter().zip(&b.boundary_regions) {
        if x.feature != y.feature || x.lineage != y.lineage || !region(grid, &x.region, &y.region) {
            return Err("transport boundary identity changed");
        }
    }
    Ok(())
}
