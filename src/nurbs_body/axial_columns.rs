//! Extrude each planar chart over its own uninterrupted material intervals.
//! The planar incidence is computed once on a unit-height reference. Overlaps
//! of neighbouring intervals become rectangular interfaces on the originals.
use crate::{
    constraint_system::Ratio,
    exact::bezier::Q,
    incidence::{BlockSide, Incidence},
    nurbs_interface::{BoundaryRegion, VolumeInterface},
};
use std::collections::BTreeMap;
type Result<T> = std::result::Result<T, &'static str>;
use crate::{incidence::Orientation, nurbs_body::geometry::stored};
use std::collections::BTreeSet;

pub(crate) struct AxialRun {
    pub id: String,
    pub height: [Q; 2],
}

impl AxialRun {
    fn side(&self, axis: usize, upper: bool) -> BoundaryRegion {
        BoundaryRegion {
            parent_id: self.id.clone(),
            axis,
            upper,
            domain: [[Ratio::zero(), Ratio::one()]; 2],
        }
    }

    fn lateral(&self, side: &BlockSide, levels: [&Q; 2]) -> Result<BoundaryRegion> {
        let mut r = self.side(side.axis, side.upper);
        let height = &self.height[1] - &self.height[0];
        let parameter = |z: &Q| stored(&((z - &self.height[0]) / &height));
        r.domain[1] = [parameter(levels[0])?, parameter(levels[1])?];
        Ok(r)
    }
}

#[derive(Default)]
pub(crate) struct ColumnIncidence {
    pub exterior: Vec<BoundaryRegion>,
    pub interfaces: Vec<VolumeInterface>,
}
impl ColumnIncidence {
    fn column(&mut self, runs: &[AxialRun]) {
        for (i, run) in runs.iter().enumerate() {
            if i == 0 || runs[i - 1].height[1] != run.height[0] {
                self.exterior.push(run.side(2, false));
            }
            if let Some(next) = runs.get(i + 1).filter(|n| n.height[0] == run.height[1]) {
                self.interfaces.push(VolumeInterface {
                    first: run.side(2, true),
                    second: next.side(2, false),
                    orientation: crate::nurbs_interface::IDENTITY,
                });
            } else {
                self.exterior.push(run.side(2, true));
            }
        }
    }

    /// The axial parameter increases in every column. Its normalised range
    /// on the common physical interval may differ on the two neighbours.
    fn connect(
        &mut self,
        a: (&BlockSide, &[AxialRun]),
        b: (&BlockSide, &[AxialRun]),
        orientation: Orientation,
    ) -> Result<()> {
        if orientation.swap || orientation.flip_second {
            return Err("column_trace_orientation_mismatch");
        }
        let levels: BTreeSet<_> =
            a.1.iter()
                .chain(b.1)
                .flat_map(|run| run.height.iter())
                .collect();
        let levels: Vec<_> = levels.into_iter().collect();
        for window in levels.windows(2) {
            let domain = [window[0], window[1]];
            let covers = |r: &&AxialRun| &r.height[0] <= window[0] && window[1] <= &r.height[1];
            let first =
                a.1.iter()
                    .find(covers)
                    .map(|r| r.lateral(a.0, domain))
                    .transpose()?;
            let second =
                b.1.iter()
                    .find(covers)
                    .map(|r| r.lateral(b.0, domain))
                    .transpose()?;
            match (first, second) {
                (Some(first), Some(second)) => self.interfaces.push(VolumeInterface {
                    first,
                    second,
                    orientation,
                }),
                (Some(side), None) | (None, Some(side)) => self.exterior.push(side),
                (None, None) => (),
            }
        }
        Ok(())
    }
}

/// Parameter 2 is the increasing axial direction. Partial intervals on
/// neighbouring charts must use affine axial parameters. Complete intervals
/// may share a nonlinear axial parameterization if the traces compare exactly.
pub(crate) fn connect_columns(
    topology: &Incidence,
    columns: &BTreeMap<String, Vec<AxialRun>>,
) -> Result<ColumnIncidence> {
    if !topology.collapsed.is_empty() {
        return Err("column_collapsed_reference_face");
    }
    let mut result = ColumnIncidence::default();
    for runs in columns.values() {
        if runs.is_empty()
            || runs.iter().any(|r| r.height[0] >= r.height[1])
            || runs.windows(2).any(|p| p[0].height[1] > p[1].height[0])
        {
            return Err("column_invalid_axial_intervals");
        }
        result.column(runs);
    }
    let lookup = |s: &BlockSide| {
        columns
            .get(&s.block)
            .map(Vec::as_slice)
            .ok_or("column_unknown_reference")
    };
    for link in &topology.interfaces {
        if link.first.axis >= 2 || link.second.axis >= 2 {
            return Err("column_reference_interface_not_lateral");
        }
        result.connect(
            (&link.first, lookup(&link.first)?),
            (&link.second, lookup(&link.second)?),
            link.orientation,
        )?;
    }
    for side in topology.exterior.iter().filter(|s| s.axis != 2) {
        result.exterior.extend(
            lookup(side)?
                .iter()
                .map(|run| run.side(side.axis, side.upper)),
        );
    }
    Ok(result)
}
