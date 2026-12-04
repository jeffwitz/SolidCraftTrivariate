//! Seeded topology generator for the edge-generality sweep. It writes
//! `sketch_layers_v2` recipes only; no production predicate selects a case.
//!
//! Outlines are built from integer multiples of the rational unit directions
//! (1,0), (0,1), (3,4)/5 and (4,3)/5, so every side has a rational length.
//! Holes and pockets are placed in disjoint slots of an inner box that stays
//! clear of every outline side.
use solidcraft_trivariate::json::{self, Json};

pub struct Prng(u64);

impl Prng {
    pub fn new(seed: u64) -> Self {
        Self(seed)
    }
    pub fn next(&mut self, limit: u64) -> i64 {
        self.0 = self
            .0
            .wrapping_mul(6364136223846793005)
            .wrapping_add(1442695040888963407);
        ((self.0 >> 33) % limit) as i64
    }
}

#[derive(Clone, Debug)]
pub enum Outline {
    Rectangle,
    Trapezoid,
    Hexagon,
    L,
    U,
    T,
}

pub const OUTLINES: [Outline; 6] = [
    Outline::Rectangle,
    Outline::Trapezoid,
    Outline::Hexagon,
    Outline::L,
    Outline::U,
    Outline::T,
];

#[derive(Clone, Debug)]
pub enum Hole {
    Square,
    Tilted,
    Circle,
}

#[derive(Clone, Debug)]
pub struct Spec {
    pub id: String,
    pub outline: Outline,
    /// Unit length of the outline lattice (mm).
    pub unit: i64,
    pub height: i64,
    pub holes: Vec<Hole>,
    pub pocket: Option<i64>,
}

/// Counter-clockwise outline and the inner slots `[x0, y0, size]` that are
/// strictly inside it with a clearance of at least one unit.
fn outline(kind: &Outline, u: i64) -> (Vec<[i64; 2]>, Vec<[i64; 3]>) {
    match kind {
        // 40u x 20u.
        Outline::Rectangle => (
            vec![[0, 0], [40 * u, 0], [40 * u, 20 * u], [0, 20 * u]],
            (0..3).map(|i| [(4 + 12 * i) * u, 5 * u, 10 * u]).collect(),
        ),
        // Slanted sides along (3,4)/5 and (-3,4)/5, length 25u.
        Outline::Trapezoid => (
            vec![[0, 0], [60 * u, 0], [45 * u, 20 * u], [15 * u, 20 * u]],
            (0..3).map(|i| [(11 + 12 * i) * u, 3 * u, 10 * u]).collect(),
        ),
        // Hexagon with sides along (4,3)/5 and (4,-3)/5, length 20u.
        Outline::Hexagon => (
            vec![
                [16 * u, 0],
                [52 * u, 0],
                [68 * u, 12 * u],
                [52 * u, 24 * u],
                [16 * u, 24 * u],
                [0, 12 * u],
            ],
            (0..3).map(|i| [(10 + 14 * i) * u, 7 * u, 10 * u]).collect(),
        ),
        Outline::L => (
            vec![
                [0, 0],
                [40 * u, 0],
                [40 * u, 14 * u],
                [14 * u, 14 * u],
                [14 * u, 36 * u],
                [0, 36 * u],
            ],
            vec![
                [16 * u, 2 * u, 10 * u],
                [28 * u, 2 * u, 10 * u],
                [2 * u, 18 * u, 10 * u],
            ],
        ),
        Outline::U => (
            vec![
                [0, 0],
                [42 * u, 0],
                [42 * u, 30 * u],
                [30 * u, 30 * u],
                [30 * u, 14 * u],
                [12 * u, 14 * u],
                [12 * u, 30 * u],
                [0, 30 * u],
            ],
            vec![
                [16 * u, 2 * u, 10 * u],
                [1 * u, 16 * u, 10 * u],
                [31 * u, 16 * u, 10 * u],
            ],
        ),
        Outline::T => (
            vec![
                [0, 18 * u],
                [14 * u, 18 * u],
                [14 * u, 0],
                [28 * u, 0],
                [28 * u, 18 * u],
                [42 * u, 18 * u],
                [42 * u, 32 * u],
                [0, 32 * u],
            ],
            vec![
                [2 * u, 20 * u, 10 * u],
                [30 * u, 20 * u, 10 * u],
                [16 * u, 2 * u, 10 * u],
            ],
        ),
    }
}

fn text_list(items: impl IntoIterator<Item = String>) -> String {
    items
        .into_iter()
        .map(|s| format!("\"{s}\""))
        .collect::<Vec<_>>()
        .join(",")
}

fn polygon_operation(id: &str, vertices: &[[i64; 2]], interval: [i64; 2]) -> String {
    let entities = text_list((0..vertices.len()).map(|i| format!("{id}-edge-{i}")));
    format!(
        r#"{{"id":"{id}","operation_id":"{id}-op","operation":"remove","z_interval_mm":{interval:?},"vertices":{vertices:?},"entity_ids":[{entities}]}}"#
    )
}

/// Exact rational quadratic circle of `corpus::plate`, centered in a slot.
fn circle_operation(id: &str, center: [i64; 2], radius: i64, interval: [i64; 2]) -> String {
    let controls = [
        (1, 0, 1),
        (1, 1, 1),
        (0, 2, 2),
        (-2, 2, 2),
        (-4, 0, 4),
        (-4, -4, 4),
        (0, -8, 8),
        (8, -8, 8),
        (16, 0, 16),
    ]
    .map(|(x, y, w)| {
        format!(
            "[{},{},{w}]",
            center[0] * w + radius * x,
            center[1] * w + radius * y
        )
    })
    .join(",");
    format!(
        r#"{{"id":"{id}","operation_id":"{id}-op","operation":"remove","z_interval_mm":{interval:?},"nurbs_entities":[{{"id":"{id}-curve","degree":2,"knots":[0,0,0,1,1,3,3,7,7,10,10,10],"controls":[{controls}]}}]}}"#
    )
}

fn hole_operation(id: &str, hole: &Hole, slot: [i64; 3], u: i64, interval: [i64; 2]) -> String {
    let [x, y, s] = slot;
    match hole {
        Hole::Square => polygon_operation(
            id,
            &[
                [x + 2 * u, y + 2 * u],
                [x + s - 2 * u, y + 2 * u],
                [x + s - 2 * u, y + s - 2 * u],
                [x + 2 * u, y + s - 2 * u],
            ],
            interval,
        ),
        // A square of side 5u with sides along (4,3)/5 and (-3,4)/5.
        Hole::Tilted => {
            let (x, y) = (x + (s - 7 * u) / 2, y + (s - 7 * u) / 2);
            polygon_operation(
                id,
                &[
                    [x + 3 * u, y],
                    [x + 7 * u, y + 3 * u],
                    [x + 4 * u, y + 7 * u],
                    [x, y + 4 * u],
                ],
                interval,
            )
        }
        Hole::Circle => circle_operation(id, [x + s / 2, y + s / 2], (s / 2) - 2 * u, interval),
    }
}

pub fn recipe(spec: &Spec) -> Json {
    let u = spec.unit;
    let (vertices, slots) = outline(&spec.outline, u);
    let h = spec.height;
    let mut operations = Vec::new();
    for (i, hole) in spec.holes.iter().enumerate() {
        operations.push(hole_operation(
            &format!("hole{i}"),
            hole,
            slots[i],
            u,
            [0, h],
        ));
    }
    if let Some(depth) = spec.pocket {
        let slot = slots[spec.holes.len()];
        operations.push(hole_operation(
            "pocket",
            &Hole::Square,
            slot,
            u,
            [h - depth, h],
        ));
    }
    let entities = text_list((0..vertices.len()).map(|i| format!("{}-outline-{i}", spec.id)));
    json::parse(&format!(
        r#"{{"family":"sketch_layers_v2","base_operation_id":"{id}-op","outer":{{"id":"{id}-outline","vertices":{vertices:?},"entity_ids":[{entities}]}},"operations":[{ops}],"height_mm":{h}}}"#,
        id = spec.id,
        ops = operations.join(",")
    ))
    .unwrap()
}

/// Seeded specification `case`; topology varies with the case index so that
/// every outline appears with 0..=3 holes, circular and polygonal holes and
/// blind pockets.
pub fn spec(case: usize, seed: u64) -> Spec {
    let mut prng = Prng::new(seed ^ (case as u64).wrapping_mul(0x9e37_79b9_7f4a_7c15));
    let outline = OUTLINES[case % OUTLINES.len()].clone();
    let hole_count = (case / OUTLINES.len()) % 4;
    let kinds = [Hole::Square, Hole::Tilted, Hole::Circle];
    let holes = (0..hole_count.min(2))
        .map(|_| kinds[prng.next(3) as usize].clone())
        .chain((hole_count == 3).then_some(Hole::Circle))
        .collect::<Vec<_>>();
    let unit = 1 + prng.next(2);
    let height = 6 + 2 * prng.next(5);
    let pocket = (holes.len() < 3 && prng.next(3) == 0).then(|| height / 2);
    Spec {
        id: format!("gen{case:02}"),
        outline,
        unit,
        height,
        holes,
        pocket,
    }
}
