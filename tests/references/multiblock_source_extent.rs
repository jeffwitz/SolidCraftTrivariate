//! Independent local width bound for the generated monomial plate images.
//!
//! Resolve the two source face lineages directly from the stored inventory,
//! then inspect the endpoint controls of their common block edges. No kernel
//! contact parameter, size preflight, refusal or construction report is used.

use num_rational::BigRational;
use num_traits::{Signed, Zero};
use solidcraft_trivariate::json::Json;
use std::collections::BTreeMap;

fn side(row: &Json) -> (usize, usize) {
    let bytes = row.field("side").unwrap().text().unwrap().as_bytes();
    assert_eq!(bytes.len(), 2);
    let axis = match bytes[0] {
        b'u' => 0,
        b'v' => 1,
        b'w' => 2,
        _ => panic!("unknown tensor face axis"),
    };
    let upper = match bytes[1] {
        b'0' => 0,
        b'1' => 1,
        _ => panic!("unknown tensor face endpoint"),
    };
    (axis, upper)
}

pub fn minimum_extent(model: &Json, operation: &str, entity: &str) -> (BigRational, usize) {
    let mut caps = BTreeMap::new();
    let mut walls = BTreeMap::new();
    for row in model.field("design_faces").unwrap().items().unwrap() {
        let lineage = row.field("lineage").unwrap();
        if lineage.field("operation_id").unwrap().text().unwrap() != operation {
            continue;
        }
        let block = row.field("block").unwrap().text().unwrap();
        match lineage.field("role").unwrap().text().unwrap() {
            "cap_end" => assert!(caps.insert(block, side(row)).is_none()),
            "lateral" if lineage.field("sketch_entity_id").unwrap().text().unwrap() == entity => {
                assert!(walls.insert(block, side(row)).is_none());
            }
            _ => {}
        }
    }
    let mut bound: Option<BigRational> = None;
    let mut spans = 0;
    for block in model.field("blocks").unwrap().items().unwrap() {
        let id = block.field("id").unwrap().text().unwrap();
        let (Some(&(cap_axis, cap_upper)), Some(&(wall_axis, wall_upper))) =
            (caps.get(id), walls.get(id))
        else {
            continue;
        };
        assert_ne!(cap_axis, wall_axis);
        let degrees: Vec<usize> = block
            .field("degrees")
            .unwrap()
            .items()
            .unwrap()
            .iter()
            .map(|number| number.number().unwrap())
            .collect();
        assert_eq!(
            degrees,
            [1, 1, 1],
            "the generated selected spans are trilinear"
        );
        let controls: Vec<[i64; 4]> = block
            .field("controls")
            .unwrap()
            .items()
            .unwrap()
            .iter()
            .map(|row| {
                row.items()
                    .unwrap()
                    .iter()
                    .map(|number| number.number().unwrap())
                    .collect::<Vec<_>>()
                    .try_into()
                    .unwrap()
            })
            .collect();
        assert_eq!(controls.len(), 8);
        assert!(controls[0][3] > 0);
        assert!(controls.iter().all(|control| control[3] == controls[0][3]));
        let point = |index: [usize; 3]| -> [BigRational; 3] {
            let control = controls[(index[0] * 2 + index[1]) * 2 + index[2]];
            std::array::from_fn(|axis| BigRational::new(control[axis].into(), control[3].into()))
        };
        let edge_axis = 3 - cap_axis - wall_axis;
        let mut start = [0; 3];
        start[cap_axis] = cap_upper;
        start[wall_axis] = wall_upper;
        let mut end = start;
        end[edge_axis] = 1;
        let first = point(start);
        let last = point(end);
        let physical_edge_axes: Vec<_> = (0..3).filter(|&axis| first[axis] != last[axis]).collect();
        assert_eq!(
            physical_edge_axes.len(),
            1,
            "only monomial image frames are generated"
        );
        let physical_edge_axis = physical_edge_axes[0];
        for endpoint in [start, end] {
            let origin = point(endpoint);
            for transverse_axis in [wall_axis, cap_axis] {
                let mut opposite = endpoint;
                opposite[transverse_axis] ^= 1;
                let opposite = point(opposite);
                // Removing the longitudinal coordinate is the exact normal
                // projection in this frame. Its single remaining coordinate
                // has an exact rational norm; tangential shear is excluded.
                let extents: Vec<_> = (0..3)
                    .filter(|&axis| axis != physical_edge_axis)
                    .map(|axis| (&opposite[axis] - &origin[axis]).abs())
                    .filter(|value| !value.is_zero())
                    .collect();
                assert_eq!(extents.len(), 1, "the transverse frame must be orthogonal");
                let width = extents[0].clone();
                bound = Some(bound.map_or(width.clone(), |current| current.min(width)));
            }
        }
        spans += 1;
    }
    (
        bound.expect("the selected source face pair has no block spans"),
        spans,
    )
}
