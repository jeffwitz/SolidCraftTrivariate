//! Exact circular through-bores in a polygonal sheared prism.
pub(crate) mod sector;
use crate::{
    bracket::BracketBlock,
    perforated_prism::{build_perforated_prism, LoopProfile, PerforatedPrism},
    polygon_prism::Vertex,
};
use sector::{Rail, Sweep, QUADRANTS};
use std::collections::BTreeSet;

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct CircularPolygonBore {
    pub id: String,
    pub center_mm: [i32; 2],
    pub radius_mm: i32,
    pub guard_mm: i32,
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct CircularPolygonPrism {
    pub outer: LoopProfile,
    pub bores: Vec<CircularPolygonBore>,
    pub height_mm: i32,
    pub top_shift_mm: [i32; 2],
}

fn valid_bore_id(id: &str) -> bool {
    !id.is_empty() && id.len() <= 18 && id.bytes().all(|b| b.is_ascii_alphanumeric() || b == b'_')
}

fn checked_control(value: i128) -> Result<i64, &'static str> {
    i64::try_from(value).map_err(|_| "circular polygon control exceeds i64")
}

fn quarter_net(
    bore: &CircularPolygonBore,
    height: i32,
    shift: [i32; 2],
    quadrant: usize,
    half: usize,
) -> Result<BracketBlock, &'static str> {
    if quadrant > 3 || half > 1 {
        return Err("invalid circular polygon sector");
    }
    // Retain the fixed gauge (base two, split factor four) on this wire.
    let raw = Sweep::Whole { height, shift }.sector(
        bore.center_mm,
        [Rail::Guard(bore.guard_mm), Rail::Circle(bore.radius_mm)],
        quadrant,
        half,
    );
    let controls = raw
        .into_iter()
        .map(|[x, y, z, w]| {
            Ok([
                checked_control(x)?,
                checked_control(y)?,
                checked_control(z)?,
                checked_control(w)?,
            ])
        })
        .collect::<Result<Vec<_>, &'static str>>()?;
    if controls.iter().any(|p| p[3] <= 0) {
        return Err("nonpositive circular polygon weight");
    }
    let sector = QUADRANTS[quadrant];
    Ok(BracketBlock {
        id: format!(
            "bore_{}_sector_{}_half_{}_z0_{}",
            bore.id, sector, half, height
        ),
        degrees: [2, 1, 1],
        controls,
    })
}

/// Construct an audited-domain candidate made of a G18 exterior and exact
/// rational annuli around one to four circular through-bores.
pub fn build_circular_polygon_prism(
    recipe: &CircularPolygonPrism,
) -> Result<Vec<BracketBlock>, &'static str> {
    if !(1..=4).contains(&recipe.bores.len())
        || recipe.outer.vertices.len() + 4 * recipe.bores.len() > 32
    {
        return Err("circular polygon bore count or vertex budget out of range");
    }
    let mut bore_ids = BTreeSet::new();
    let mut all_ids = BTreeSet::new();
    if recipe.outer.id.is_empty() || !all_ids.insert(recipe.outer.id.clone()) {
        return Err("invalid circular polygon outer loop id");
    }
    for vertex in &recipe.outer.vertices {
        if vertex.id.is_empty() || !all_ids.insert(vertex.id.clone()) {
            return Err("duplicate circular polygon vertex identity");
        }
    }
    let mut bores = recipe.bores.iter().collect::<Vec<_>>();
    bores.sort_by(|a, b| a.id.cmp(&b.id));
    let mut guard_loops = Vec::with_capacity(bores.len());
    for bore in &bores {
        if !valid_bore_id(&bore.id) || !bore_ids.insert(bore.id.clone()) {
            return Err("invalid or duplicate circular polygon bore id");
        }
        if !all_ids.insert(bore.id.clone()) {
            return Err("circular polygon bore id collides with a profile identity");
        }
        if bore.radius_mm < 1 || i64::from(bore.guard_mm) < 2 * i64::from(bore.radius_mm) {
            return Err("circular polygon guard must be at least twice the positive radius");
        }
        let loop_id = format!("guard_{}", bore.id);
        if !all_ids.insert(loop_id.clone()) {
            return Err("circular polygon guard loop id collision");
        }
        let c = bore.center_mm.map(i64::from);
        let g = i64::from(bore.guard_mm);
        let points = [
            [c[0] + g, c[1]],
            [c[0], c[1] + g],
            [c[0] - g, c[1]],
            [c[0], c[1] - g],
        ];
        let suffixes = ["e", "n", "w", "s"];
        let mut vertices = Vec::with_capacity(4);
        for (point, suffix) in points.into_iter().zip(suffixes) {
            if point.iter().any(|x| !(-64..=64).contains(x)) {
                return Err("circular polygon guard vertex outside native domain");
            }
            let id = format!("g_{}_{}", bore.id, suffix);
            if !all_ids.insert(id.clone()) {
                return Err("circular polygon guard vertex id collision");
            }
            vertices.push(Vertex {
                id,
                xy_mm: [point[0] as i32, point[1] as i32],
            });
        }
        guard_loops.push(LoopProfile {
            id: loop_id,
            vertices,
        });
    }
    let mut blocks = build_perforated_prism(&PerforatedPrism {
        outer: recipe.outer.clone(),
        holes: guard_loops,
        height_mm: recipe.height_mm,
        top_shift_mm: recipe.top_shift_mm,
    })?;
    for bore in bores {
        for quadrant in 0..4 {
            for half in 0..2 {
                blocks.push(quarter_net(
                    bore,
                    recipe.height_mm,
                    recipe.top_shift_mm,
                    quadrant,
                    half,
                )?);
            }
        }
    }
    blocks.sort_by(|a, b| a.id.cmp(&b.id));
    Ok(blocks)
}
