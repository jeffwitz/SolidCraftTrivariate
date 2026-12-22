//! Independent curves: f = c + h*t*(1-t)/(1+m*t*(1-t)), X=a+t*(b-a).
//! The authored (weighted X, weighted f, weight) cubic has integer controls.
use super::reference::*;
use solidcraft_trivariate::{
    json::{object, Json},
    section_patches::{NativeFeature, TransverseProfileRequest},
};

pub fn combined() -> Part {
    Part {
        name: "combined".into(),
        size: [32, 24, 16],
        wells: vec![
            [4, 10, 2, 6],
            [4, 10, 10, 20],
            [13, 19, 4, 18],
            [22, 28, 8, 12],
        ],
        side: [2, 25, 4, 11],
        depth: 15,
        reverse: true,
    }
}

// Two serial wells start at different X, so each joint acquires an
// internal break when the other tool starts or ends inside its projection.
pub fn staggered() -> Part {
    let mut part = combined();
    part.name = "staggered".into();
    part.wells[1] = [6, 12, 10, 20];
    part
}

#[derive(Clone, Copy, Debug)]
pub struct Bends {
    pub wall: i64,
    pub side: i64,
    pub weight: i64,
}

pub const STRONG: Bends = Bends {
    wall: 3,
    side: 8,
    weight: 1,
};

impl Bends {
    // Separate denominators for walls at different depths and the blind profile.
    pub fn shape(self, well: Option<usize>, high: bool) -> (i64, i64) {
        let (h, m) = match well {
            Some(i) => (self.wall, self.weight + i as i64 % 2),
            None => (self.side, self.weight + 2),
        };
        (if high { h } else { -h }, m)
    }
}

fn num(x: i64) -> Json {
    Json::Number(x.to_string())
}
fn contour(part: &Part, p: Placement, well: Option<usize>, bends: Bends) -> Json {
    let (name, [a, b, c, d]) = match well {
        Some(i) => (format!("well-{i}"), part.wells[i]),
        None => ("slot".to_owned(), part.side),
    };
    let point = |[x, y, w]: [i64; 3]| {
        let [u, v, l] = p.frame;
        assert_eq!(p.scale % l, 0);
        Json::Array(
            [
                w * p.origin[0] + (x * u - y * v) * (p.scale / l),
                w * p.origin[1] + (x * v + y * u) * (p.scale / l),
                w,
            ]
            .map(num)
            .to_vec(),
        )
    };
    let arc = |y: i64, high: bool| {
        let (h, m) = bends.shape(well, high);
        let n = 3 + m;
        vec![
            [3 * a, 3 * y, 3],
            [n * a + b - a, n * y + h, n],
            [n * b - b + a, n * y + h, n],
            [3 * b, 3 * y, 3],
        ]
    };
    let mut edges = [
        ("front", arc(c, false)),
        ("right", vec![[b, c, 1], [b, d, 1]]),
        ("back", arc(d, true)),
        ("left", vec![[a, c, 1], [a, d, 1]]),
    ];
    if part.reverse {
        edges.reverse();
    }
    let entities = edges
        .into_iter()
        .map(|(side, mut net)| {
            if matches!(side, "back" | "left") != part.reverse {
                net.reverse();
            }
            let n = net.len();
            object([
                ("id", Json::String(part.id(&format!("{name}-{side}")))),
                ("degree", num(n as i64 - 1)),
                (
                    "knots",
                    Json::Array((0..2 * n).map(|k| num((k / n) as i64)).collect()),
                ),
                (
                    "controls",
                    Json::Array(net.into_iter().map(point).collect()),
                ),
            ])
        })
        .collect();
    Json::Array(entities)
}

pub fn inputs(part: &Part, p: Placement, bends: Bends) -> (Json, TransverseProfileRequest) {
    let (mut base, mut lateral) = part.inputs(p);
    let Json::Array(ops) = fields(&mut base).get_mut("operations").unwrap() else {
        unreachable!()
    };
    for (i, op) in ops.iter_mut().enumerate() {
        let map = fields(op);
        map.remove("vertices");
        map.remove("entity_ids");
        map.insert("nurbs_entities".into(), contour(part, p, Some(i), bends));
    }
    fields(&mut lateral.profile).insert(
        "nurbs_entities".into(),
        contour(
            part,
            Placement {
                scale: p.scale,
                ..BASE
            },
            None,
            bends,
        ),
    );
    (base, lateral)
}

pub fn compile(part: &Part, p: Placement, bends: Bends) -> Result<NativeFeature, &'static str> {
    let (base, req) = inputs(part, p, bends);
    NativeFeature::compile_orthogonal_crossing(part.id("body"), base, req)
}
