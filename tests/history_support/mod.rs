//! SolidCraft histories and matching sections for the history tests.
#![allow(dead_code)]

use num_bigint::BigInt;
use num_traits::{One, Zero};
use solidcraft_trivariate::{
    exact::bezier::Q,
    json::{self, Json},
    nurbs_body::layered_section::LayeredSectionInput,
    rounded_planar_section::RoundedPlanarBlock,
};
use std::{fs, path::PathBuf};

/// The six public parts.
pub const PUBLIC: [&str; 6] = [
    "rod_tangent",
    "flange_eight_holes",
    "lever_tangent_top",
    "tube_on_plate",
    "rod_web_from_minus_10",
    "rod_three_eyes",
];

pub fn q(v: i64) -> Q {
    Q::from_integer(v.into())
}

pub fn read(path: &str) -> Json {
    let path = PathBuf::from(env!("CARGO_MANIFEST_DIR"))
        .join("tests/fixtures")
        .join(path);
    json::parse(&fs::read_to_string(path).unwrap()).unwrap()
}

pub fn read_counterexample(path: &str) -> Json {
    let path = PathBuf::from(env!("CARGO_MANIFEST_DIR"))
        .join("tests/counterexamples")
        .join(path);
    json::parse(&fs::read_to_string(path).unwrap()).unwrap()
}

pub fn input(directory: &str, prefix: &str) -> LayeredSectionInput {
    LayeredSectionInput::from_documents(
        &read(&format!("{directory}/{prefix}blocks.json")),
        &read(&format!("{directory}/{prefix}layers.json")),
    )
    .unwrap()
}

pub fn public(name: &str) -> (LayeredSectionInput, Json) {
    let directory = "rounded_planar_layered_body";
    let history = read(&format!("{directory}/histories/{name}.json"));
    (input(directory, &format!("{name}.")), history)
}

pub fn member<'a>(value: &'a mut Json, key: &str) -> &'a mut Json {
    let Json::Object(o) = value else {
        panic!("object expected at {key}")
    };
    o.get_mut(key).unwrap_or_else(|| panic!("missing {key}"))
}

pub fn list(value: &mut Json) -> &mut Vec<Json> {
    let Json::Array(items) = value else {
        panic!("list expected")
    };
    items
}

pub fn commands(history: &mut Json) -> &mut Vec<Json> {
    list(member(member(history, "script"), "commands"))
}

pub fn feature(command: &mut Json) -> &mut Json {
    member(member(command, "params"), "feature")
}

/// A finite decimal, written exactly.
pub fn decimal(value: &Q) -> Json {
    let ten = Q::from_integer(10.into());
    let (mut v, mut power) = (value.clone(), 0);
    while !v.is_integer() {
        (v, power) = (v * &ten, power + 1);
        assert!(power < 200, "{value} is no finite decimal");
    }
    Json::String(format!("{}e-{power}", v.numer()))
}

pub fn number(value: &Json) -> Q {
    let (Json::Number(t) | Json::String(t)) = value else {
        panic!("number expected")
    };
    let t = t.trim().trim_end_matches("mm").trim();
    let (mantissa, exponent) = t.split_once(['e', 'E']).unwrap_or((t, "0"));
    let (whole, fraction) = mantissa.split_once('.').unwrap_or((mantissa, ""));
    let digits: BigInt = format!("{whole}{fraction}").parse().unwrap();
    let power = exponent.parse::<i64>().unwrap() - fraction.len() as i64;
    let scale = Q::from_integer(BigInt::from(10).pow(power.unsigned_abs() as u32));
    Q::from_integer(digits) * if power < 0 { scale.recip() } else { scale }
}

/// Quarter turns about z, then a power of ten, then a shift.
#[derive(Clone, Debug)]
pub struct Motion {
    pub quarters: u8,
    pub scale: Q,
    pub shift: [Q; 3],
}

impl Motion {
    pub fn new(quarters: u8, power: i32, shift: [i64; 3]) -> Self {
        let scale = Q::from_integer(BigInt::from(10).pow(power.unsigned_abs()));
        let scale = if power < 0 { scale.recip() } else { scale };
        Self {
            quarters,
            shift: shift.map(|v| q(v) * &scale),
            scale,
        }
    }

    fn turn(&self, p: [Q; 2]) -> [Q; 2] {
        (0..self.quarters % 4).fold(p, |[x, y], _| [-y, x])
    }

    fn plane(&self, p: [Q; 2]) -> [Q; 2] {
        let [x, y] = self.turn(p);
        [
            x * &self.scale + &self.shift[0],
            y * &self.scale + &self.shift[1],
        ]
    }

    fn height(&self, z: &Q) -> Q {
        z * &self.scale + &self.shift[2]
    }

    /// Image of a plane point and of a height.
    pub fn place(&self, p: [Q; 2], z: &Q) -> ([Q; 2], Q) {
        (self.plane(p), self.height(z))
    }

    pub fn section(&self, input: &LayeredSectionInput) -> LayeredSectionInput {
        let mut out = input.clone();
        out.heights.iter_mut().for_each(|z| *z = self.height(z));
        for c in out.blocks.iter_mut().flat_map(|b| &mut b.controls) {
            let [x, y] = self.plane([&c[0] / &c[2], &c[1] / &c[2]]);
            *c = [x * &c[2], y * &c[2], c[2].clone()];
        }
        out
    }

    pub fn history(&self, document: &Json) -> Json {
        let mut out = document.clone();
        for command in commands(&mut out) {
            let f = feature(command);
            match f.field("type").unwrap().text().unwrap() {
                "box" => self.cuboid(f),
                "cylinder" => {
                    self.point(member(f, "base"));
                    self.lengths(f, &["radius", "height"]);
                }
                "extrude" => self.lengths(member(f, "extent"), &["distance"]),
                "sketch" => self.sketch(f),
                other => panic!("no motion for {other}"),
            }
        }
        out
    }

    fn lengths(&self, object: &mut Json, keys: &[&str]) {
        for key in keys {
            let value = member(object, key);
            *value = decimal(&(number(value) * &self.scale));
        }
    }

    fn point(&self, value: &mut Json) {
        let [x, y, z] = list(value).as_mut_slice() else {
            panic!("three coordinates")
        };
        let [u, v] = self.plane([number(x), number(y)]);
        (*x, *y, *z) = (decimal(&u), decimal(&v), decimal(&self.height(&number(z))));
    }

    fn cuboid(&self, f: &mut Json) {
        let size = ["length", "width"].map(|k| number(f.field(k).unwrap()));
        let corner: Vec<Q> = f
            .field("corner")
            .unwrap()
            .items()
            .unwrap()
            .iter()
            .map(number)
            .collect();
        let a = self.plane([corner[0].clone(), corner[1].clone()]);
        let b = self.plane([&corner[0] + &size[0], &corner[1] + &size[1]]);
        let low = [0, 1].map(|i| (&a[i]).min(&b[i]).clone());
        let high = [0, 1].map(|i| (&a[i]).max(&b[i]).clone());
        let [x, y] = &low;
        *member(f, "corner") = Json::Array(vec![
            decimal(x),
            decimal(y),
            decimal(&self.height(&corner[2])),
        ]);
        *member(f, "length") = decimal(&(&high[0] - x));
        *member(f, "width") = decimal(&(&high[1] - y));
        self.lengths(f, &["height"]);
    }

    fn sketch(&self, f: &mut Json) {
        let plane = member(f, "plane");
        let height = plane.field("distance").map_or_else(|_| Q::zero(), number);
        *plane = offset_plane(&self.height(&height));
        let sketch = member(f, "sketch");
        for p in list(member(sketch, "points")) {
            let pos = member(p, "pos");
            let at: Vec<Q> = pos.items().unwrap().iter().map(number).collect();
            let [x, y] = self.plane([at[0].clone(), at[1].clone()]);
            *pos = Json::Array(vec![decimal(&x), decimal(&y)]);
        }
        for c in list(member(sketch, "curves")) {
            if c.field("r").is_ok() {
                self.lengths(c, &["r"]);
            }
        }
    }
}

fn offset_plane(height: &Q) -> Json {
    let text = |t: &str| Json::String(t.to_owned());
    json::object([
        ("type", text("offset")),
        (
            "base",
            json::object([("type", text("origin")), ("name", text("XY"))]),
        ),
        ("distance", decimal(height)),
    ])
}

fn add(feature: Json) -> Json {
    json::object([
        ("command", Json::String("timeline.add".to_owned())),
        ("params", json::object([("feature", feature)])),
    ])
}

fn decimals(values: &[Q]) -> Json {
    Json::Array(values.iter().map(decimal).collect())
}

fn solid(operation: &str, kind: &str, rest: Vec<(&str, Json)>) -> Json {
    let text = |t: &str| Json::String(t.to_owned());
    let head = vec![("operation", text(operation)), ("type", text(kind))];
    add(Json::Object(
        head.into_iter()
            .chain(rest)
            .map(|(k, v)| (k.to_owned(), v))
            .collect(),
    ))
}

pub fn history(steps: Vec<Json>) -> Json {
    json::object([("script", json::object([("commands", Json::Array(steps))]))])
}

pub fn cuboid(operation: &str, corner: [Q; 3], size: [Q; 3]) -> Json {
    let [l, w, h] = size.each_ref().map(decimal);
    let corner = decimals(&corner);
    solid(
        operation,
        "box",
        vec![
            ("corner", corner),
            ("length", l),
            ("width", w),
            ("height", h),
        ],
    )
}

pub fn cylinder(operation: &str, base: [Q; 3], radius: &Q, height: &Q) -> Json {
    let axis = Json::Array(["0", "0", "1"].map(|v| Json::Number(v.to_owned())).to_vec());
    let rest = vec![
        ("base", decimals(&base)),
        ("axis", axis),
        ("radius", decimal(radius)),
        ("height", decimal(height)),
    ];
    solid(operation, "cylinder", rest)
}

/// A curve between numbered points. A circle has its radius.
pub enum Drawn {
    Line(usize, usize),
    /// Counterclockwise from the first to the second around the third.
    Arc(usize, usize, usize),
    Circle(usize, Q),
}

/// A sketch and its extrusion.
pub fn extrusion(
    operation: &str,
    id: usize,
    points: &[[Q; 2]],
    curves: &[Drawn],
    heights: [Q; 2],
) -> Vec<Json> {
    let n = |i: usize| Json::Number(i.to_string());
    let text = |t: &str| Json::String(t.to_owned());
    let curves = curves.iter().enumerate().map(|(i, c)| {
        let own = match c {
            Drawn::Line(a, b) => vec![("type", text("line")), ("a", n(*a)), ("b", n(*b))],
            Drawn::Arc(a, b, c) => {
                vec![
                    ("type", text("arc")),
                    ("a", n(*a)),
                    ("b", n(*b)),
                    ("c", n(*c)),
                ]
            }
            Drawn::Circle(c, r) => vec![("type", text("circle")), ("c", n(*c)), ("r", decimal(r))],
        };
        let all = own
            .into_iter()
            .chain([("id", n(i)), ("construction", Json::Bool(false))]);
        Json::Object(all.map(|(k, v)| (k.to_owned(), v)).collect())
    });
    let points = points.iter().map(|p| json::object([("pos", decimals(p))]));
    let sketch = json::object([
        ("points", Json::Array(points.collect())),
        ("curves", Json::Array(curves.collect())),
    ]);
    let extent = json::object([
        ("convention", text("total_distance")),
        ("direction", text("positive")),
        ("distance", decimal(&(&heights[1] - &heights[0]))),
    ]);
    vec![
        add(json::object([
            ("type", text("sketch")),
            ("id", n(id)),
            ("plane", offset_plane(&heights[0])),
            ("sketch", sketch),
        ])),
        solid(
            operation,
            "extrude",
            vec![
                ("sketch", n(id)),
                ("profiles", json::object([("type", text("all"))])),
                ("extent", extent),
            ],
        ),
    ]
}

/// A small deterministic generator.
pub struct Draw(u64);

impl Draw {
    pub fn new(seed: u64) -> Self {
        Self(seed.wrapping_mul(0x9e37_79b9_7f4a_7c15) | 1)
    }

    pub fn below(&mut self, bound: i64) -> i64 {
        self.0 ^= self.0 << 13;
        self.0 ^= self.0 >> 7;
        self.0 ^= self.0 << 17;
        (self.0 % bound as u64) as i64
    }
}

/// A section, and the steps of its history.
pub type Part = (LayeredSectionInput, Vec<Json>);

/// A grid of square blocks with one through box and one pocket removed.
pub fn grid(draw: &mut Draw) -> Part {
    let (nx, ny) = (4 + draw.below(3), 4 + draw.below(3));
    let cell = 1 + draw.below(9);
    let (low, top) = (1 + draw.below(5), 7 + draw.below(5));
    let pocket = [nx - 2, ny - 2];
    let (mut blocks, mut material) = (Vec::new(), Vec::new());
    for (i, j) in (0..nx).flat_map(|i| (0..ny).map(move |j| (i, j))) {
        if [i, j] != [1, 1] {
            let at = |a: i64, b: i64| [q((i + a) * cell), q((j + b) * cell), Q::one()];
            let controls = vec![at(0, 0), at(0, 1), at(1, 0), at(1, 1)];
            blocks.push(RoundedPlanarBlock {
                degrees: [1, 1],
                controls,
            });
            material.push(vec![true, [i, j] != pocket]);
        }
    }
    let solid = |op: &str, [i, j]: [i64; 2], [nx, ny]: [i64; 2], [z0, z1]: [i64; 2]| {
        cuboid(
            op,
            [i * cell, j * cell, z0].map(q),
            [nx * cell, ny * cell, z1 - z0].map(q),
        )
    };
    let steps = vec![
        solid("new_body", [0, 0], [nx, ny], [0, top]),
        solid("cut", [1, 1], [1, 1], [0, top]),
        solid("cut", pocket, [1, 1], [low, top]),
    ];
    (
        LayeredSectionInput {
            blocks,
            heights: [0, low, top].map(q).to_vec(),
            material,
        },
        steps,
    )
}

/// Blocks of a ring, one for each quarter turn from a rational direction.
/// Points are rounded on a grid of 1e-9 of the radius, as a layout would do.
fn ring(radii: [&Q; 2], start: [Q; 2], quarters: usize) -> Vec<RoundedPlanarBlock> {
    let grid = Q::from_integer(BigInt::from(10).pow(9));
    let turned = |k: usize| (0..k).fold(start.clone(), |[x, y], _| [-y, x]);
    (0..quarters)
        .map(|k| {
            let (a, b) = (turned(k), turned(k + 1));
            let corner = [0, 1].map(|i| &a[i] + &b[i]);
            let controls = radii.iter().flat_map(|r| {
                [(&a, 1), (&corner, 1), (&b, 2)].map(|(p, w)| {
                    let [x, y] = [0, 1].map(|i| (&p[i] * &grid).round() / &grid * *r * q(w));
                    [x, y, q(w)]
                })
            });
            RoundedPlanarBlock {
                degrees: [1, 2],
                controls: controls.collect(),
            }
        })
        .collect()
}

/// A flanged tube from three cylinders, in blocks that start at a Pythagorean
/// angle, so that no control is on an axis.
pub fn tube(draw: &mut Draw) -> Part {
    let inner = q(2 + draw.below(20));
    let middle = &inner + q(1 + draw.below(9));
    let outer = &middle + q(1 + draw.below(20));
    let (low, top) = (1 + draw.below(5), 7 + draw.below(5));
    tube_with_radii(inner, middle, outer, q(low), q(top))
}

pub fn tube_with_radii(inner: Q, middle: Q, outer: Q, low: Q, top: Q) -> Part {
    let start = [Q::new(20.into(), 29.into()), Q::new(21.into(), 29.into())];
    let mut blocks = ring([&inner, &middle], start.clone(), 4);
    blocks.extend(ring([&middle, &outer], start, 4));
    let material = (0..8).map(|k| vec![true, k < 4]).collect();
    let solid = |op: &str, r: &Q, z: &Q, h: &Q| cylinder(op, [q(0), q(0), z.clone()], r, h);
    let steps = vec![
        solid("new_body", &outer, &q(0), &low),
        solid("join", &middle, &q(0), &top),
        solid("cut", &inner, &q(0), &top),
    ];
    (
        LayeredSectionInput {
            blocks,
            heights: [q(0), low, top].to_vec(),
            material,
        },
        steps,
    )
}

/// Half a ring from a sketch of two arcs and two lines. One arc is drawn
/// against the direction of the loop.
pub fn half_ring(draw: &mut Draw) -> Part {
    let inner = q(2 + draw.below(20));
    let outer = &inner + q(1 + draw.below(20));
    let top = q(1 + draw.below(9));
    let blocks = ring([&inner, &outer], [q(1), q(0)], 2);
    let p = |x: &Q| [x.clone(), q(0)];
    let points = [p(&q(0)), p(&outer), p(&-&outer), p(&-&inner), p(&inner)];
    let curves = [
        Drawn::Arc(1, 2, 0),
        Drawn::Line(2, 3),
        Drawn::Arc(4, 3, 0),
        Drawn::Line(4, 1),
    ];
    let steps = extrusion("new_body", 7, &points, &curves, [q(0), top.clone()]);
    (
        LayeredSectionInput {
            blocks,
            heights: vec![q(0), top],
            material: vec![vec![true]; 2],
        },
        steps,
    )
}
