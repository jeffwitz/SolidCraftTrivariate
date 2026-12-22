//! Finite-depth circular excavations in exact sheared polygonal prisms.
use crate::{
    bracket::BracketBlock,
    circular_polygon::{
        sector::{Rail, Sweep, QUADRANTS},
        CircularPolygonBore,
    },
    perforated_prism::{build_perforated_prism, LoopProfile, PerforatedPrism},
    polygon_prism::Vertex,
};
use std::collections::BTreeSet;

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct IntervalBore {
    pub bore: CircularPolygonBore,
    pub z_interval_mm: [i32; 2],
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct IntervalBorePrism {
    pub outer: LoopProfile,
    pub bores: Vec<IntervalBore>,
    pub height_mm: i32,
    pub top_shift_mm: [i32; 2],
}

fn block_from_homogeneous(
    id: String,
    degrees: [usize; 3],
    controls: Vec<[i128; 4]>,
) -> Result<BracketBlock, &'static str> {
    let expected = degrees.into_iter().try_fold(1_usize, |n, degree| {
        n.checked_mul(degree + 1)
            .ok_or("interval_bore_control_count_overflow")
    })?;
    if controls.len() != expected {
        return Err("interval_bore_control_count_mismatch");
    }
    if controls.iter().any(|p| p[3] <= 0) {
        return Err("interval_bore_nonpositive_weight");
    }
    let controls = crate::exact::homogeneous_i64(
        &controls,
        "interval_bore_zero_homogeneous_net",
        ["interval_bore_control_exceeds_i64"; 4],
    )?;
    Ok(BracketBlock {
        id,
        degrees,
        controls,
    })
}

fn slice_prism_block(
    block: &BracketBlock,
    height: i32,
    z0: i32,
    z1: i32,
) -> Result<BracketBlock, &'static str> {
    let dw = block.degrees[2];
    if dw != 1 {
        return Err("interval_bore_source_must_be_linearly_extruded");
    }
    let controls = crate::exact::linear_layer(&block.controls, height, [z0, z1])?;
    block_from_homogeneous(
        format!("{}_z{}_{}", block.id, z0, z1),
        block.degrees,
        controls,
    )
}

fn guard_loop(bore: &CircularPolygonBore) -> Result<LoopProfile, &'static str> {
    let [cx, cy] = bore.center_mm.map(i64::from);
    let g = i64::from(bore.guard_mm);
    let points = [[cx + g, cy], [cx, cy + g], [cx - g, cy], [cx, cy - g]];
    if points.iter().flatten().any(|&v| !(-64..=64).contains(&v)) {
        return Err("interval_bore_guard_outside_domain");
    }
    Ok(LoopProfile {
        id: format!("guard_{}", bore.id),
        vertices: points
            .into_iter()
            .zip(["e", "n", "w", "s"])
            .map(|(xy, direction)| Vertex {
                id: format!("g_{}_{}", bore.id, direction),
                xy_mm: [xy[0] as i32, xy[1] as i32],
            })
            .collect(),
    })
}

#[derive(Clone, Copy)]
enum RingKind {
    GuardToCircle,
    CircleToInnerDiamond,
}

#[derive(Clone, Copy)]
struct Slab {
    height_mm: i32,
    shift_mm: [i32; 2],
    z0: i32,
    z1: i32,
}

impl Slab {
    fn sweep(self) -> Sweep {
        Sweep::Slab {
            height: self.height_mm,
            shift: self.shift_mm,
            z: [self.z0, self.z1],
        }
    }
}

fn ring_block(
    bore: &CircularPolygonBore,
    slab: Slab,
    quadrant: usize,
    half: usize,
    kind: RingKind,
) -> Result<BracketBlock, &'static str> {
    let circle = Rail::Circle(bore.radius_mm);
    let (rails, prefix) = match kind {
        RingKind::GuardToCircle => (
            [Rail::Guard(bore.guard_mm), circle],
            format!("bore_{}_sector", bore.id),
        ),
        RingKind::CircleToInnerDiamond => (
            [circle, Rail::Core(bore.radius_mm)],
            format!("bore_{}_fill_sector", bore.id),
        ),
    };
    let controls = slab.sweep().sector(bore.center_mm, rails, quadrant, half);
    let quadrant_name = QUADRANTS[quadrant];
    block_from_homogeneous(
        format!(
            "{prefix}_{quadrant_name}_half_{half}_z{}_{}",
            slab.z0, slab.z1
        ),
        [2, 1, 1],
        controls,
    )
}

fn core_block(
    bore: &CircularPolygonBore,
    slab: Slab,
    quadrant: usize,
) -> Result<BracketBlock, &'static str> {
    let controls = slab.sweep().core(bore.center_mm, bore.radius_mm, quadrant);
    let name = QUADRANTS[quadrant];
    block_from_homogeneous(
        format!(
            "bore_{}_core_sector_{name}_z{}_{}",
            bore.id, slab.z0, slab.z1
        ),
        [1, 1, 1],
        controls,
    )
}

pub(crate) fn validate(recipe: &IntervalBorePrism) -> Result<Vec<IntervalBore>, &'static str> {
    if !(1..=4).contains(&recipe.bores.len())
        || !(1..=64).contains(&recipe.height_mm)
        || recipe.outer.vertices.len() + 4 * recipe.bores.len() > 32
        || recipe.top_shift_mm.iter().any(|x| !(-32..=32).contains(x))
    {
        return Err("interval_bore_recipe_range");
    }
    let mut ids = BTreeSet::new();
    if recipe.outer.id.is_empty() || !ids.insert(recipe.outer.id.clone()) {
        return Err("interval_bore_invalid_outer_id");
    }
    for vertex in &recipe.outer.vertices {
        if vertex.id.is_empty() || !ids.insert(vertex.id.clone()) {
            return Err("interval_bore_duplicate_profile_id");
        }
    }
    let mut bores = recipe.bores.clone();
    bores.sort_by(|a, b| a.bore.id.cmp(&b.bore.id));
    for interval in &bores {
        let bore = &interval.bore;
        if bore.id.is_empty()
            || bore.id.len() > 18
            || !bore
                .id
                .bytes()
                .all(|c| c.is_ascii_alphanumeric() || c == b'_')
            || !ids.insert(bore.id.clone())
        {
            return Err("interval_bore_invalid_or_duplicate_id");
        }
        if bore.radius_mm < 1 || i64::from(bore.guard_mm) < 2 * i64::from(bore.radius_mm) {
            return Err("interval_bore_guard_radius");
        }
        if interval.z_interval_mm[0] < 0
            || interval.z_interval_mm[0] >= interval.z_interval_mm[1]
            || interval.z_interval_mm[1] > recipe.height_mm
        {
            return Err("interval_bore_z_interval");
        }
        let guard = guard_loop(bore)?;
        if !ids.insert(guard.id) {
            return Err("interval_bore_duplicate_profile_id");
        }
        for vertex in guard.vertices {
            if !ids.insert(vertex.id) {
                return Err("interval_bore_duplicate_profile_id");
            }
        }
    }
    Ok(bores)
}

/// Build a G21 partition with exact axial events, guard annuli and filled disk
/// sectors only on material slabs. This function constructs a candidate; a
/// caller must run the independent interval-bore audit before adoption.
pub fn build_interval_bore_prism(
    recipe: &IntervalBorePrism,
) -> Result<Vec<BracketBlock>, &'static str> {
    let bores = validate(recipe)?;
    let base = prepare_profile(recipe, &bores)?;
    let mut blocks = Vec::new();
    for [z0, z1] in layer_intervals(recipe.height_mm, &bores) {
        blocks.extend(build_layer(&base, recipe, &bores, z0, z1)?);
    }
    sort_partition(&mut blocks)?;
    Ok(blocks)
}

pub(crate) fn layer_intervals(height: i32, bores: &[IntervalBore]) -> Vec<[i32; 2]> {
    let mut events = BTreeSet::from([0, height]);
    for bore in bores {
        events.insert(bore.z_interval_mm[0]);
        events.insert(bore.z_interval_mm[1]);
    }
    let events = events.into_iter().collect::<Vec<_>>();
    events.windows(2).map(|z| [z[0], z[1]]).collect()
}

pub(crate) fn prepare_profile(
    recipe: &IntervalBorePrism,
    bores: &[IntervalBore],
) -> Result<Vec<BracketBlock>, &'static str> {
    let guards = bores
        .iter()
        .map(|bore| guard_loop(&bore.bore))
        .collect::<Result<Vec<_>, _>>()?;
    build_perforated_prism(&PerforatedPrism {
        outer: recipe.outer.clone(),
        holes: guards,
        height_mm: recipe.height_mm,
        top_shift_mm: recipe.top_shift_mm,
    })
}

pub(crate) fn build_layer(
    base: &[BracketBlock],
    recipe: &IntervalBorePrism,
    bores: &[IntervalBore],
    z0: i32,
    z1: i32,
) -> Result<Vec<BracketBlock>, &'static str> {
    let mut blocks = Vec::new();
    let slab = Slab {
        height_mm: recipe.height_mm,
        shift_mm: recipe.top_shift_mm,
        z0,
        z1,
    };
    for block in base {
        blocks.push(slice_prism_block(block, recipe.height_mm, z0, z1)?);
    }
    for interval in bores {
        let bore = &interval.bore;
        for quadrant in 0..4 {
            for half in 0..2 {
                blocks.push(ring_block(
                    bore,
                    slab,
                    quadrant,
                    half,
                    RingKind::GuardToCircle,
                )?);
            }
        }
        let [lo, hi] = interval.z_interval_mm;
        if z1 <= lo || z0 >= hi {
            for quadrant in 0..4 {
                for half in 0..2 {
                    blocks.push(ring_block(
                        bore,
                        slab,
                        quadrant,
                        half,
                        RingKind::CircleToInnerDiamond,
                    )?);
                }
            }
            for quadrant in 0..4 {
                blocks.push(core_block(bore, slab, quadrant)?);
            }
        }
    }
    Ok(blocks)
}

pub(crate) fn sort_partition(blocks: &mut [BracketBlock]) -> Result<(), &'static str> {
    blocks.sort_by(|a, b| a.id.cmp(&b.id));
    let mut ids = BTreeSet::new();
    if blocks.iter().any(|block| !ids.insert(block.id.clone())) {
        return Err("interval_bore_duplicate_block_id");
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    fn recipe(interval: [i32; 2]) -> IntervalBorePrism {
        IntervalBorePrism {
            outer: LoopProfile {
                id: "outer".into(),
                vertices: [[-20, -20], [20, -20], [20, 20], [-20, 20]]
                    .into_iter()
                    .enumerate()
                    .map(|(i, xy_mm)| Vertex {
                        id: format!("v{i}"),
                        xy_mm,
                    })
                    .collect(),
            },
            bores: vec![IntervalBore {
                bore: CircularPolygonBore {
                    id: "pilot".into(),
                    center_mm: [0, 0],
                    radius_mm: 3,
                    guard_mm: 6,
                },
                z_interval_mm: interval,
            }],
            height_mm: 8,
            top_shift_mm: [2, -1],
        }
    }

    #[test]
    fn finite_interval_adds_caps_only_on_material_sides() {
        let blocks = build_interval_bore_prism(&recipe([2, 6])).unwrap();
        let ids = blocks
            .iter()
            .map(|b| b.id.as_str())
            .collect::<BTreeSet<_>>();
        assert!(ids.contains("bore_pilot_sector_east_half_0_z2_6"));
        assert!(ids.contains("bore_pilot_fill_sector_east_half_0_z0_2"));
        assert!(ids.contains("bore_pilot_fill_sector_east_half_0_z6_8"));
        assert!(ids.contains("bore_pilot_core_sector_east_z0_2"));
        assert!(!ids.contains("bore_pilot_core_sector_east_z2_6"));
        assert!(blocks.iter().all(|b| b.controls.iter().all(|p| p[3] > 0)));
    }

    #[test]
    fn through_interval_has_no_disk_filler_and_invalid_intervals_refuse() {
        let blocks = build_interval_bore_prism(&recipe([0, 8])).unwrap();
        assert!(blocks
            .iter()
            .all(|b| !b.id.contains("fill_sector") && !b.id.contains("core_sector")));
        for interval in [[0, 0], [6, 2], [-1, 4], [4, 9]] {
            assert!(build_interval_bore_prism(&recipe(interval)).is_err());
        }
    }

    #[test]
    fn bore_order_does_not_change_the_partition() {
        let mut first = recipe([1, 7]);
        first.bores.push(IntervalBore {
            bore: CircularPolygonBore {
                id: "second".into(),
                center_mm: [10, 10],
                radius_mm: 2,
                guard_mm: 4,
            },
            z_interval_mm: [3, 6],
        });
        let mut second = first.clone();
        second.bores.reverse();
        assert_eq!(
            build_interval_bore_prism(&first).unwrap(),
            build_interval_bore_prism(&second).unwrap()
        );
    }
}
