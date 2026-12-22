//! Read-only inspection of frozen *inputs*. No builder or measurement is invoked.
#[path = "../../../tests/references/stations/mod.rs"]
mod data;
use solidcraft_trivariate::json::Json;

// Closed bounding rectangle from the source vertices or the XYW control hull.
fn bounds(loop_data: &Json) -> [[i64; 2]; 2] {
    let vertices = loop_data.field("vertices");
    let points = vertices.unwrap_or_else(|_| {
        loop_data.field("nurbs_entities").unwrap().items().unwrap()[0]
            .field("controls")
            .unwrap()
    });
    let mut out = [[i64::MAX, i64::MIN]; 2];
    for pt in points.items().unwrap() {
        let v = pt.items().unwrap();
        let w = v.get(2).map_or(1, |x| x.number::<i64>().unwrap());
        for axis in 0..2 {
            let x = v[axis].number::<i64>().unwrap();
            assert!(w > 0 && x % w == 0);
            out[axis][0] = out[axis][0].min(x / w);
            out[axis][1] = out[axis][1].max(x / w);
        }
    }
    out
}
fn inner(a: [i64; 2], b: [i64; 2]) -> bool {
    a[0] > b[0] && a[1] < b[1]
}
fn check(levels: &[(i64, Json)]) -> bool {
    let mut envelopes = Vec::new();
    for (_, section) in levels {
        let stock = bounds(section.field("outer").unwrap());
        let holes = section.field("operations").unwrap().items().unwrap();
        let level: Vec<_> = holes.iter().map(bounds).collect();
        for b in &level {
            if !(0..2).all(|d| inner(b[d], stock[d])) {
                return false;
            }
        }
        envelopes.push(level);
    }
    let n = envelopes[0].len();
    assert!(envelopes.iter().all(|v| v.len() == n));
    // Same separating coordinate and order at both heights: the strict
    // inequalities persist throughout linear interpolation.
    (0..n).all(|i| {
        (0..i).all(|j| {
            (0..2).any(|d| {
                [(i, j), (j, i)]
                    .iter()
                    .any(|&(a, b)| envelopes.iter().all(|v| v[a][d][1] < v[b][d][0]))
            })
        })
    })
}
fn main() {
    let args: Vec<_> = std::env::args().skip(1).collect();
    let seed = u64::from_str_radix(&args[1][..16], 16).unwrap();
    match args[0].as_str() {
        "L1" => {
            let (key, j) = &data::sections(Some(seed))[args[2].parse::<usize>().unwrap()];
            eprintln!("{key}");
            println!("{j}");
        }
        "L3" => {
            for (i, draw) in data::lofts(seed, true).iter().enumerate() {
                println!("strong/{i} strict source boxes: {}", check(&draw.sections));
                if args.get(2).is_some_and(|s| s == &i.to_string()) {
                    for (h, j) in &draw.sections {
                        println!("{h} {j}");
                    }
                }
            }
        }
        "L5" => {
            for (i, p) in data::profiles(seed).iter().take(20).enumerate() {
                if p.hole > 0 && p.quarters == 4 {
                    println!("revolution/{i} {p:?}");
                }
            }
        }
        _ => panic!("expected L1, L3 or L5"),
    }
}
