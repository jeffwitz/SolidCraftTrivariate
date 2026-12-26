//! Exact coverage of parent sides by semantic and interface rectangles.

use super::*;
use crate::exact::vector::Coefficient;
use crate::nurbs_interface::{Traces, DEFAULT_INTERFACE_CELL_BUDGET};
use std::{
    cmp::Ordering,
    collections::{BTreeMap, BTreeSet},
};

const MAX_SIDE_RECTANGLES: usize = 65_536;

fn less(a: Ratio, b: Ratio) -> bool {
    a.cmp_value(&b) == Ordering::Less
}
fn contains(outer: [Ratio; 2], inner: [Ratio; 2]) -> bool {
    !less(inner[0], outer[0]) && !less(outer[1], inner[1])
}

fn cover_side<C: Coefficient>(
    parent: &TensorParent<C>,
    axis: usize,
    upper: bool,
    regions: &[&BoundaryRegion],
) -> Result<(), &'static str> {
    let whole = BoundaryRegion::whole(parent, axis, upper).map_err(|_| "invalid parent side")?;
    let mut cuts: [Vec<Ratio>; 2] = whole.domain.map(Vec::from);
    for region in regions {
        region
            .validate(parent)
            .map_err(|_| "invalid boundary/interface region")?;
        for (axis, values) in cuts.iter_mut().enumerate() {
            values.extend(region.domain[axis]);
        }
    }
    for values in &mut cuts {
        values.sort_by(Ratio::cmp_value);
        values.dedup();
    }
    if (cuts[0].len() - 1)
        .checked_mul(cuts[1].len() - 1)
        .is_none_or(|n| n > MAX_SIDE_RECTANGLES)
    {
        return Err("parent side coverage budget exceeded");
    }
    for x in cuts[0].windows(2) {
        for y in cuts[1].windows(2) {
            let domain = [[x[0], x[1]], [y[0], y[1]]];
            let count = regions
                .iter()
                .filter(|r| (0..2).all(|a| contains(r.domain[a], domain[a])))
                .count();
            if count != 1 {
                return Err("missing or overlapping parent boundary regions");
            }
        }
    }
    Ok(())
}

impl<C: Coefficient> TensorBody<C> {
    /// Checks the combinatorial coorientation of every parent interface.
    /// With positive interior map orientation, this ensures adjacent parent
    /// interiors occupy opposite sides of the shared face. Trace equality and
    /// geometric injectivity remain separate checks.
    pub fn validate_interface_orientation(&self) -> Result<(), &'static str> {
        for link in &self.interfaces {
            if !super::geometry::opposed(&link.first, &link.second, link.orientation) {
                return Err("NURBS interface does not have opposed parent orientations");
            }
        }
        Ok(())
    }

    /// Validates parent data, exact interface maps and complete side coverage.
    /// Global physical injectivity belongs to the constructor's separate proof.
    pub fn validate_structure(&self) -> Result<BodyStructure, &'static str> {
        if self.parents.is_empty() {
            return Err("empty NURBS body");
        }
        let mut traces = BTreeMap::new();
        let mut report = BodyStructure {
            parents: self.parents.len(),
            spans: 0,
            controls: 0,
            compared_interface_cells: 0,
        };
        for parent in &self.parents {
            parent.validate().map_err(|_| "invalid NURBS parent")?;
            if traces
                .insert(parent.id.as_str(), Traces::new(parent))
                .is_some()
            {
                return Err("duplicate NURBS parent identity");
            }
            report.controls += parent.controls.len();
            report.spans += parent
                .knots
                .iter()
                .map(|axis| {
                    axis.windows(2)
                        .filter(|pair| less(pair[0], pair[1]))
                        .count()
                })
                .product::<usize>();
        }
        let lookup = |id: &str| traces.get(id).ok_or("unknown NURBS parent");
        let mut sides: BTreeMap<(&str, usize, bool), Vec<&BoundaryRegion>> = BTreeMap::new();
        for face in &self.boundary_regions {
            if face.feature.is_empty() {
                return Err("empty design-face provenance");
            }
            let Json::Object(metadata) = &face.metadata else {
                return Err("design-region metadata must be an object");
            };
            if ["block", "side", "feature", "lineage", "parent_region"]
                .iter()
                .any(|key| metadata.contains_key(*key))
            {
                return Err("reserved key in design-region metadata");
            }
            lookup(&face.region.parent_id)?;
            sides
                .entry((&face.region.parent_id, face.region.axis, face.region.upper))
                .or_default()
                .push(&face.region);
        }
        for link in &self.interfaces {
            let first = lookup(&link.first.parent_id)?;
            let second = lookup(&link.second.parent_id)?;
            let certificate = link
                .compare_traces(first, second, DEFAULT_INTERFACE_CELL_BUDGET)
                .map_err(|_| "NURBS interface mismatch")?;
            report.compared_interface_cells += certificate.compared_cells;
            for region in [&link.first, &link.second] {
                sides
                    .entry((&region.parent_id, region.axis, region.upper))
                    .or_default()
                    .push(region);
            }
        }
        for parent in &self.parents {
            for axis in 0..3 {
                for upper in [false, true] {
                    let regions = sides
                        .remove(&(parent.id.as_str(), axis, upper))
                        .unwrap_or_default();
                    cover_side(parent, axis, upper, &regions)?;
                }
            }
        }
        if !sides.is_empty() {
            return Err("unknown parent side in body topology");
        }
        self.validate_edges()?;
        Ok(report)
    }

    fn validate_edges(&self) -> Result<(), &'static str> {
        let mut keys = BTreeSet::new();
        let mut assigned = BTreeSet::new();
        for edge in &self.embedded_edges {
            let mut pair = edge.adjacent_design_faces.clone();
            pair.sort();
            if pair[0].is_empty()
                || pair[0] == pair[1]
                || edge.segments.is_empty()
                || !keys.insert((pair, edge.piece_index))
            {
                return Err("invalid embedded design-edge identity");
            }
            for fold in &edge.segments {
                let parent = self.parent(&fold.parent_id)?;
                let mut axes = [fold.crease_axis, fold.outer_axis, fold.axial_axis];
                axes.sort();
                if axes != [0, 1, 2]
                    || fold.source_blocks.is_empty()
                    || fold.source_blocks.iter().any(String::is_empty)
                    || !assigned.insert((
                        fold.parent_id.as_str(),
                        fold.crease_axis,
                        fold.crease,
                        fold.outer_axis,
                        fold.outer_upper,
                    ))
                {
                    return Err("invalid embedded fold assignment");
                }
                let domain = parent.domain().map_err(|_| "invalid parent domain")?;
                if !less(domain[fold.crease_axis][0], fold.crease)
                    || !less(fold.crease, domain[fold.crease_axis][1])
                {
                    return Err("embedded crease outside parent interior");
                }
            }
        }
        Ok(())
    }
}
