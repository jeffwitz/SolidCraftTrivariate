//! Independent integer solids. A box is [xmin, xmax, ymin, ymax].
use solidcraft_trivariate::{
    exact::bezier::Q,
    json::{object, Json},
    section_patches::{NativeFeature, PocketFrame, TransverseProfileRequest},
};

pub type Rect = [i64; 4];
#[derive(Clone, Debug)]
pub struct Part {
    pub name: String,
    pub size: [i64; 3],
    pub wells: Vec<Rect>,
    pub side: Rect,
    pub depth: i64,
    pub reverse: bool,
}

pub fn twin() -> Part {
    Part {
        name: "twin".into(),
        size: [22, 20, 12],
        wells: vec![[3, 8, 2, 10], [12, 16, 5, 17]],
        side: [2, 14, 4, 8],
        depth: 12,
        reverse: false,
    }
}

// Two openings share a projection, a third sits to the side. The blind
// cutter exits the first well before meeting the next one.
pub fn series() -> Part {
    Part {
        name: "series".into(),
        wells: vec![[4, 9, 2, 6], [4, 9, 9, 14], [12, 17, 5, 11]],
        side: [2, 19, 3, 7],
        depth: 16,
        ..twin()
    }
}

pub fn split_floor() -> Part {
    Part {
        name: "split".into(),
        wells: vec![[4, 9, 2, 15], [12, 17, 5, 16]],
        side: [2, 19, 3, 7],
        depth: 10,
        reverse: true,
        ..twin()
    }
}

pub fn generate() -> Vec<Part> {
    let mut seed = 0x5ca7_2026_d1e5_u64;
    let mut rnd = |n: i64| {
        seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1);
        ((seed >> 32) as i64) % n
    };
    (0..50)
        .map(|i| {
            let count = 1 + rnd(3);
            let mut wells = vec![];
            let depth = 10 + rnd(4);
            let mut x = 3 + rnd(3);
            for _ in 0..count {
                let end = x + 3 + rnd(3);
                let y = 2 + rnd(3);
                let back = if rnd(2) == 0 {
                    depth - 2 - rnd(2)
                } else {
                    depth + 2 + rnd(4)
                };
                wells.push([x, end, y, back]);
                x = end + 2 + rnd(4);
            }
            let far = wells.last().unwrap()[1];
            let right = if rnd(2) == 0 { far - 1 } else { far + 2 };
            if rnd(2) == 0 {
                wells.reverse();
            }
            Part {
                name: format!("case-{i}"),
                size: [x + 4, depth + 8, 15 + rnd(4)],
                wells,
                side: [1, right, 2 + rnd(4), 9 + rnd(4)],
                depth,
                reverse: rnd(2) == 0,
            }
        })
        .collect()
}

#[derive(Clone, Copy, Debug)]
pub struct Placement {
    pub origin: [i64; 2],
    // The local first unit direction is (a,b)/d.
    pub frame: [i64; 3],
    pub scale: i64,
}

pub const BASE: Placement = Placement {
    origin: [0, 0],
    frame: [1, 0, 1],
    scale: 1,
};
pub const COPIES: [Placement; 5] = [
    BASE,
    Placement {
        origin: [-49, 112],
        ..BASE
    },
    Placement {
        frame: [0, 1, 1],
        ..BASE
    },
    Placement { scale: 3, ..BASE },
    Placement {
        origin: [83, -50],
        frame: [3, 4, 5],
        scale: 5,
    },
];

fn num(x: i64) -> Json {
    Json::Number(x.to_string())
}
fn q(n: i64, d: i64) -> Q {
    Q::new(n.into(), d.into())
}
pub fn fields(j: &mut Json) -> &mut std::collections::BTreeMap<String, Json> {
    let Json::Object(f) = j else {
        panic!("expected object")
    };
    f
}

impl Placement {
    fn world(self, [x, y]: [i64; 2]) -> [i64; 2] {
        let [a, b, d] = self.frame;
        [
            self.origin[0] + (x * a - y * b) * self.scale / d,
            self.origin[1] + (x * b + y * a) * self.scale / d,
        ]
    }
    pub fn local(self, [x, y, z, w]: [i64; 4]) -> [i64; 3] {
        assert!(w > 0);
        let (x, y) = (x - w * self.origin[0], y - w * self.origin[1]);
        let [a, b, d] = self.frame;
        let divisor = d * w * self.scale;
        [a * x + b * y, -b * x + a * y, d * z].map(|n| {
            assert_eq!(n % divisor, 0);
            n / divisor
        })
    }
}

impl Part {
    pub fn id(&self, s: &str) -> String {
        format!("{}-{s}", self.name)
    }
    pub fn rect(&self, p: Placement, name: &str, [x, u, y, v]: Rect) -> Json {
        let mut corners = [[x, y], [u, y], [u, v], [x, v]];
        let mut names = ["front", "right", "back", "left"];
        if self.reverse {
            corners[1..].reverse();
            names.reverse();
        }
        if name == "slot" {
            let entities = (0..4)
                .map(|i| {
                    let points = [i, (i + 1) % 4].map(|j| {
                        let [x, y] = p.world(corners[j]);
                        Json::Array([x, y, 1].map(num).to_vec())
                    });
                    object([
                        ("id", Json::String(self.id(&format!("{name}-{}", names[i])))),
                        ("degree", num(1)),
                        ("knots", Json::Array([0, 0, 1, 1].map(num).to_vec())),
                        ("controls", Json::Array(points.to_vec())),
                    ])
                })
                .collect();
            return object([
                ("id", Json::String(self.id(name))),
                ("nurbs_entities", Json::Array(entities)),
            ]);
        }
        object([
            ("id", Json::String(self.id(name))),
            (
                "vertices",
                Json::Array(
                    corners
                        .map(|xy| Json::Array(p.world(xy).map(num).to_vec()))
                        .to_vec(),
                ),
            ),
            (
                "entity_ids",
                Json::Array(
                    names
                        .map(|e| Json::String(self.id(&format!("{name}-{e}"))))
                        .to_vec(),
                ),
            ),
        ])
    }
    pub fn inputs(&self, p: Placement) -> (Json, TransverseProfileRequest) {
        let [w, l, h] = self.size;
        let height = num(h * p.scale);
        let cuts = self
            .wells
            .iter()
            .enumerate()
            .map(|(i, &r)| {
                let mut contour = self.rect(p, &format!("well-{i}"), r);
                let f = fields(&mut contour);
                f.insert("operation".into(), Json::String("remove".into()));
                f.insert(
                    "operation_id".into(),
                    Json::String(self.id(&format!("drill-{i}"))),
                );
                f.insert(
                    "z_interval_mm".into(),
                    Json::Array(vec![num(0), height.clone()]),
                );
                contour
            })
            .collect();
        let recipe = object([
            ("base_operation_id", Json::String(self.id("extrude"))),
            ("family", Json::String("sketch_layers_v2".into())),
            ("height_mm", height),
            ("operations", Json::Array(cuts)),
            ("outer", self.rect(p, "stock", [0, w, 0, l])),
        ]);
        let [a, b, d] = p.frame;
        let lateral = TransverseProfileRequest {
            contour: self.id("slot"),
            sketch_feature: self.id("drawing"),
            host_entry_face: self.id("selected"),
            entry_face_identity: format!(
                r#"["{}","lateral","{}"]"#,
                self.id("extrude"),
                self.id("stock-front")
            ),
            frame: PocketFrame {
                origin: [p.origin[0], p.origin[1], 0].map(|x| q(x, 1)),
                x_axis: [a, b, 0].map(|x| q(x, d)),
                y_axis: [0, 0, 1].map(|x| q(x, 1)),
                normal: [b, -a, 0].map(|x| q(x, d)),
            },
            depth: q(p.scale * self.depth, 1),
            profile: self.rect(
                Placement {
                    scale: p.scale,
                    ..BASE
                },
                "slot",
                self.side,
            ),
        };
        (recipe, lateral)
    }
    pub fn compile(&self, p: Placement) -> Result<NativeFeature, &'static str> {
        let (base, req) = self.inputs(p);
        NativeFeature::compile_orthogonal_crossing(self.id("body"), base, req)
    }
    pub fn area(&self) -> i64 {
        self.size[0] * self.size[1]
            - self
                .wells
                .iter()
                .map(|[a, b, c, d]| (b - a) * (d - c))
                .sum::<i64>()
    }
    pub fn volume(&self) -> i64 {
        let [x, u, z, v] = self.side;
        let overlap = self
            .wells
            .iter()
            .map(|&[a, b, c, d]| (u.min(b) - x.max(a)) * (self.depth.min(d) - c))
            .sum::<i64>();
        self.size[2] * self.area() - ((u - x) * self.depth - overlap) * (v - z)
    }
}
