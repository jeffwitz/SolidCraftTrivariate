//! Independent sampled boundary-equation diagnostics, complementary to the
//! exact certificates and integrated volumes. No production map evaluator is
//! called; points are evaluated from the stored homogeneous tensor controls.

use solidcraft_trivariate::json::Json;

fn bernstein(degree: usize, i: usize, t: f64) -> f64 {
    let coefficient = (0..i).fold(1.0, |value, k| value * (degree - k) as f64 / (k + 1) as f64);
    coefficient * t.powi(i as i32) * (1.0 - t).powi((degree - i) as i32)
}

fn point(block: &Json, parameter: [f64; 3]) -> [f64; 3] {
    let degree: Vec<usize> = block
        .field("degrees")
        .unwrap()
        .items()
        .unwrap()
        .iter()
        .map(|value| value.number().unwrap())
        .collect();
    let controls = block.field("controls").unwrap().items().unwrap();
    let mut homogeneous = [0.0; 4];
    for i in 0..=degree[0] {
        for j in 0..=degree[1] {
            for k in 0..=degree[2] {
                let weight = bernstein(degree[0], i, parameter[0])
                    * bernstein(degree[1], j, parameter[1])
                    * bernstein(degree[2], k, parameter[2]);
                let control = controls[(i * (degree[1] + 1) + j) * (degree[2] + 1) + k]
                    .items()
                    .unwrap();
                for axis in 0..4 {
                    homogeneous[axis] += weight * control[axis].number::<i64>().unwrap() as f64;
                }
            }
        }
    }
    assert!(homogeneous[3] > 0.0);
    std::array::from_fn(|axis| homogeneous[axis] / homogeneous[3])
}

/// Check the complete set of newly tagged treatment surfaces against the
/// ideal circular normal-section equation at a tensor sample grid. For the
/// named exact witnesses this distinguishes a wrong profile or wrong location
/// even if its volume accidentally agrees.
pub fn check_circle(
    model: &Json,
    unplace: impl Fn([f64; 3]) -> [f64; 3],
    center: [f64; 2],
    radius: f64,
    height: f64,
    size: f64,
    upper: bool,
    fillet: bool,
    bore: bool,
) {
    let blocks = model.field("blocks").unwrap().items().unwrap();
    let mut checked_faces = 0;
    for face in model.field("design_faces").unwrap().items().unwrap() {
        if face
            .field("lineage")
            .and_then(|lineage| lineage.field("role"))
            .and_then(Json::text)
            != Ok("treatment")
        {
            continue;
        }
        let id = face.field("block").unwrap().text().unwrap();
        let block = blocks
            .iter()
            .find(|block| block.field("id").unwrap().text().unwrap() == id)
            .unwrap();
        let side = face.field("side").unwrap().text().unwrap().as_bytes();
        let fixed = match side[0] {
            b'u' => 0,
            b'v' => 1,
            b'w' => 2,
            _ => panic!("unknown tensor side"),
        };
        let varying: Vec<usize> = (0..3).filter(|axis| *axis != fixed).collect();
        for first in [0.0, 0.2, 0.5, 0.8, 1.0] {
            for second in [0.0, 0.2, 0.5, 0.8, 1.0] {
                let mut parameter = [0.0; 3];
                parameter[fixed] = if side[1] == b'1' { 1.0 } else { 0.0 };
                parameter[varying[0]] = first;
                parameter[varying[1]] = second;
                let p = unplace(point(block, parameter));
                let radial = ((p[0] - center[0]).powi(2) + (p[1] - center[1]).powi(2)).sqrt();
                let a = if bore {
                    radial - radius
                } else {
                    radius - radial
                };
                let b = if upper { height - p[2] } else { p[2] };
                assert!(
                    a >= -2e-10 && a <= size + 2e-10 && b >= -2e-10 && b <= size + 2e-10,
                    "contact point lies outside the requested normal section: {p:?}, a={a}, b={b}"
                );
                let error = if fillet {
                    ((a - size).powi(2) + (b - size).powi(2) - size.powi(2)).abs()
                } else {
                    (a + b - size).abs()
                };
                assert!(
                    error < 2e-10,
                    "wrong treatment surface at {p:?}, residual {error}"
                );
            }
        }
        checked_faces += 1;
    }
    assert!(
        checked_faces > 0,
        "no treatment surface has explicit provenance"
    );
}
