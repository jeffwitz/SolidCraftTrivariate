//! Exhaustive independent unit-voxel oracle on the integer input lattice.
//! No partition search, extraction, parent naming convention or midpoint test.
use super::reference::*;
use solidcraft_trivariate::{json::Json, nurbs_body::NurbsBody, nurbs_interface::BoundaryRegion};
use std::collections::{BTreeMap, BTreeSet};
type Point = [i64; 3];
type Box3 = [Point; 2];

fn rect([a, b, c, d]: Rect, x: i64, y: i64) -> bool {
    (a..b).contains(&x) && (c..d).contains(&y)
}
fn points([a, b]: Box3) -> impl Iterator<Item = Point> {
    (a[0]..b[0])
        .flat_map(move |x| (a[1]..b[1]).flat_map(move |y| (a[2]..b[2]).map(move |z| [x, y, z])))
}
fn neighbour(mut p: Point, axis: usize, upper: bool) -> Point {
    p[axis] += if upper { 1 } else { -1 };
    p
}
fn material(part: &Part, [x, y, z]: Point) -> bool {
    [x, y, z]
        .into_iter()
        .zip(part.size)
        .all(|(a, b)| (0..b).contains(&a))
        && !(y < part.depth && rect(part.side, x, z))
        && !part.wells.iter().any(|&r| rect(r, x, y))
}
fn hull(p: Placement, c: &[[i64; 4]]) -> Box3 {
    // Degree one with common weight and exactly these corners is an
    // affine, positively oriented diagonal map in the original frame.
    let (a, b) = (p.local(c[0]), p.local(c[7]));
    let lengths: [i64; 3] = std::array::from_fn(|i| b[i] - a[i]);
    let (lo, hi) = (lengths.iter().min().unwrap(), lengths.iter().max().unwrap());
    assert!(*lo > 0 && *hi <= 50 * lo);
    for (i, &point) in c.iter().enumerate() {
        assert_eq!(point[3], c[0][3]);
        assert_eq!(
            p.local(point),
            std::array::from_fn(|k| if i & (4 >> k) == 0 { a[k] } else { b[k] })
        );
    }
    [a, b]
}

fn face(part: &Part, region: &BoundaryRegion, bounds: &BTreeMap<&str, Vec<Box3>>) -> Box3 {
    let layers = &bounds[region.parent_id.as_str()];
    let k = if region.axis == 2 {
        if region.upper {
            layers.len() - 1
        } else {
            0
        }
    } else {
        let t = region.domain[1][0];
        let i = t.numerator() * layers.len() as i128;
        assert_eq!(i % t.denominator(), 0);
        let k = i / t.denominator();
        let t = region.domain[1][1];
        assert_eq!(
            t.numerator() * layers.len() as i128,
            (k + 1) * t.denominator()
        );
        k as usize
    };
    let mut surface = layers[k];
    let n = region.axis;
    let wall = surface[usize::from(region.upper)][n];
    surface[0][n] = wall;
    surface[1][n] = wall + 1;
    assert!(wall <= part.size[n]);
    surface
}

fn source(
    part: &Part,
    region: &solidcraft_trivariate::nurbs_body::DesignBoundaryRegion,
    b: [Point; 2],
) {
    let f = &region.region;
    let role = region.lineage.field("role").unwrap().text().unwrap();
    let op = region
        .lineage
        .field("operation_id")
        .unwrap()
        .text()
        .unwrap();
    let n = f.axis;
    let (normal, tangent, r, high, name) = match role {
        "cap_start" | "cap_end" => {
            assert_eq!(op, part.id("extrude"));
            assert_eq!(
                (n, b[0][n]),
                (2, if role == "cap_start" { 0 } else { part.size[2] })
            );
            return;
        }
        "pocket_floor" => {
            assert_eq!(op, part.id("slot-op"));
            assert_eq!((n, b[0][n], f.upper), (1, part.depth, false));
            return;
        }
        "lateral" => {
            assert_eq!(op, part.id("extrude"));
            (
                n,
                1 - n,
                [0, part.size[0], 0, part.size[1]],
                f.upper,
                "stock".to_string(),
            )
        }
        "through_wall" => {
            let i = (0..part.wells.len())
                .find(|&i| op == part.id(&format!("drill-{i}")))
                .unwrap();
            (n, 1 - n, part.wells[i], !f.upper, format!("well-{i}"))
        }
        "pocket_wall" => {
            assert_eq!(op, part.id("slot-op"));
            (n / 2, 2 - n, part.side, !f.upper, "slot".to_string())
        }
        _ => panic!("unknown face role {role}"),
    };
    assert_eq!(b[0][n], r[2 * normal + usize::from(high)]);
    let side = [["left", "right"], ["front", "back"]][normal][usize::from(high)];
    let entity = part.id(&format!("{name}-{side}"));
    assert_eq!(
        region
            .metadata
            .field("source_parameter_axis")
            .unwrap()
            .number::<usize>()
            .unwrap(),
        tangent
    );
    let domain = region.metadata.field("source_domain").unwrap();
    assert_eq!(
        region
            .lineage
            .field("sketch_entity_id")
            .unwrap()
            .text()
            .unwrap(),
        entity
    );
    assert_eq!(domain.field("entity_id").unwrap().text().unwrap(), entity);
    let [start, end] = domain
        .field("oriented_subinterval")
        .unwrap()
        .items()
        .unwrap()
    else {
        panic!()
    };
    let j = 2 * (1 - normal);
    let (mut a, mut u) = (r[j], r[j + 1]);
    if (side == "left" || side == "back") != part.reverse {
        std::mem::swap(&mut a, &mut u);
    }
    let integer = |t: &Json, key: &str| t.field(key).unwrap().number::<i64>().unwrap();
    for (p, t) in b.iter().zip([start, end]) {
        assert_eq!(
            (p[tangent] - a) * integer(t, "denominator"),
            (u - a) * integer(t, "numerator")
        );
    }
}

pub fn verify(part: &Part, p: Placement, body: &NurbsBody) {
    let mut cells = BTreeSet::new();
    let mut bounds = BTreeMap::new();
    for parent in &body.parents {
        assert_eq!(parent.degrees, [1; 3]);
        assert_eq!(&parent.shape[..2], &[2, 2]);
        let nz = parent.shape[2];
        // Read actual adjacent nets directly, independently of Bézier extraction.
        let layers = (0..nz - 1)
            .map(|k| {
                let c: [_; 8] = std::array::from_fn(|i| parent.controls[(i / 2) * nz + k + i % 2]);
                let b = hull(p, &c);
                for point in points(b) {
                    assert!(material(part, point), "filled a void at {point:?}");
                    assert!(cells.insert(point), "double material at {point:?}");
                }
                b
            })
            .collect();
        assert!(bounds.insert(parent.id.as_str(), layers).is_none());
    }
    assert_eq!(cells.len() as i64, part.volume());
    let mut skin = BTreeSet::new();
    for point in points([[0; 3], part.size]) {
        assert_eq!(cells.contains(&point), material(part, point));
        if cells.contains(&point) {
            for axis in 0..3 {
                for upper in [false, true] {
                    if !cells.contains(&neighbour(point, axis, upper)) {
                        let mut wall = point;
                        if upper {
                            wall[axis] += 1;
                        }
                        skin.insert((wall, axis, upper));
                    }
                }
            }
        }
    }
    for link in &body.interfaces {
        assert_eq!(link.first.axis, link.second.axis);
        assert_ne!(link.first.upper, link.second.upper);
        let o = link.orientation;
        assert!(!o.swap && !o.flip_first && !o.flip_second);
        assert_eq!(
            face(part, &link.first, &bounds),
            face(part, &link.second, &bounds)
        );
    }
    for r in &body.boundary_regions {
        let f = &r.region;
        let b = face(part, f, &bounds);
        source(part, r, b);
        for wall in points(b) {
            assert!(
                skin.remove(&(wall, f.axis, f.upper)),
                "unexpected surface {wall:?}"
            );
        }
    }
    assert!(skin.is_empty(), "missing boundary tiles");
}
