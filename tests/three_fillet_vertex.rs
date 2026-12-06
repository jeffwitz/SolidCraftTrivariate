//! Exact geometry of the three equal fillets at a cube vertex (embedded cap
//! contract, lot C): every Bézier face of the cap fillet surface is exactly
//! one quadric (the corner sphere or a straight-edge cylinder), checked as a
//! polynomial identity in the Bernstein basis of its real homogeneous
//! controls, and the sphere meets the three cylinders tangentially (exact
//! gradient equality along the seams). Independent oracle: no kernel
//! geometry routine is used, only the exported controls.

use num_bigint::BigInt;
use num_traits::{One, Zero};
use solidcraft_trivariate::edge_ops::{EdgeOperation, RationalMeasure};
use solidcraft_trivariate::nurbs_body::NurbsBody;
use solidcraft_trivariate::section_patches::{CapTreatment, SectionHistory, TreatmentStep};

fn binomial(n: usize, k: usize) -> BigInt {
    (0..k).fold(BigInt::one(), |r, i| {
        r * BigInt::from(n - i) / BigInt::from(i + 1)
    })
}

/// Bivariate polynomial in the scaled Bernstein basis
/// `u^i (1-u)^(p-i) v^j (1-v)^(q-j)` (exact integers; zero iff all
/// coefficients are zero; products are convolutions).
#[derive(Clone)]
struct Poly {
    d: [usize; 2],
    c: Vec<BigInt>,
}

impl Poly {
    fn from_bernstein(d: [usize; 2], b: &[i64]) -> Poly {
        let c = (0..=d[0])
            .flat_map(|i| (0..=d[1]).map(move |j| (i, j)))
            .map(|(i, j)| {
                BigInt::from(b[i * (d[1] + 1) + j]) * binomial(d[0], i) * binomial(d[1], j)
            })
            .collect();
        Poly { d, c }
    }

    fn mul(&self, o: &Poly) -> Poly {
        let d = [self.d[0] + o.d[0], self.d[1] + o.d[1]];
        let mut c = vec![BigInt::zero(); (d[0] + 1) * (d[1] + 1)];
        for i in 0..=self.d[0] {
            for j in 0..=self.d[1] {
                for k in 0..=o.d[0] {
                    for l in 0..=o.d[1] {
                        c[(i + k) * (d[1] + 1) + j + l] +=
                            &self.c[i * (self.d[1] + 1) + j] * &o.c[k * (o.d[1] + 1) + l];
                    }
                }
            }
        }
        Poly { d, c }
    }

    fn lin(&self, a: i64, o: &Poly, b: i64) -> Poly {
        assert_eq!(self.d, o.d);
        Poly {
            d: self.d,
            c: self
                .c
                .iter()
                .zip(&o.c)
                .map(|(x, y)| x * a + y * b)
                .collect(),
        }
    }

    fn is_zero(&self) -> bool {
        self.c.iter().all(Zero::is_zero)
    }
}

/// Homogeneous face `[X, Y, Z, W]`.
struct Face([Poly; 4]);

impl Face {
    /// `X - c W` for coordinate `k`.
    fn shifted(&self, k: usize, c: i64) -> Poly {
        self.0[k].lin(1, &self.0[3], -c)
    }

    /// `sum_k (X_k - c_k W)^2 - r^2 W^2` over the coordinates with a centre.
    fn quadric(&self, centre: [Option<i64>; 3], r: i64) -> Poly {
        let w2 = self.0[3].mul(&self.0[3]);
        let mut sum = w2.lin(-r * r, &w2, 0);
        for (k, c) in centre.iter().enumerate() {
            if let Some(c) = c {
                let s = self.shifted(k, *c);
                sum = sum.lin(1, &s.mul(&s), 1);
            }
        }
        sum
    }

    /// The four boundary curves as one-parameter faces (degree 0 across).
    fn boundaries(&self) -> Vec<[Poly; 4]> {
        let d = self.0[0].d;
        let curve = |fix_u: Option<usize>, fix_v: Option<usize>| -> [Poly; 4] {
            std::array::from_fn(|m| {
                let p = &self.0[m];
                let c: Vec<BigInt> = match (fix_u, fix_v) {
                    (Some(i), None) => (0..=d[1])
                        .map(|j| p.c[i * (d[1] + 1) + j].clone() / binomial(d[0], i))
                        .collect(),
                    (None, Some(j)) => (0..=d[0])
                        .map(|i| p.c[i * (d[1] + 1) + j].clone() / binomial(d[1], j))
                        .collect(),
                    _ => unreachable!(),
                };
                let n = c.len() - 1;
                Poly { d: [n, 0], c }
            })
        };
        vec![
            curve(Some(0), None),
            curve(Some(d[0]), None),
            curve(None, Some(0)),
            curve(None, Some(d[1])),
        ]
    }
}

fn measure(n: i128) -> RationalMeasure {
    RationalMeasure {
        numerator: n,
        denominator: 1,
    }
}

fn cube_with_three_fillets(r: i128) -> NurbsBody {
    let recipe = solidcraft_trivariate::json::parse(
        r#"{"base_operation_id":"cube-op","family":"sketch_layers_v2","height_mm":20,"operations":[],"outer":{"entity_ids":["a","b","c","d"],"id":"o","vertices":[[0,0],[20,0],[20,20],[0,20]]}}"#,
    )
    .unwrap();
    let mut history = SectionHistory::new(recipe).unwrap();
    history
        .push(TreatmentStep {
            contour: "o".into(),
            first: "a".into(),
            second: "b".into(),
            operation: EdgeOperation::Fillet {
                radius_mm: measure(r),
            },
        })
        .unwrap();
    history
        .treat_cap(CapTreatment {
            contour: "o".into(),
            upper: true,
            operation: EdgeOperation::Fillet {
                radius_mm: measure(r),
            },
        })
        .unwrap();
    history.body().unwrap()
}

/// The boundary faces (one per Bézier cell) of every region with `role`.
fn faces(body: &NurbsBody, role: &str) -> Vec<Face> {
    use solidcraft_trivariate::constraint_system::Ratio;
    let le =
        |a: Ratio, b: Ratio| a.numerator() * b.denominator() <= b.numerator() * a.denominator();
    let mut out = Vec::new();
    for region in &body.boundary_regions {
        if region.lineage.field("role").and_then(|v| v.text()).ok() != Some(role) {
            continue;
        }
        let r = &region.region;
        let parent = body.parents.iter().find(|p| p.id == r.parent_id).unwrap();
        let domain = parent.domain().unwrap();
        let end = domain[r.axis][usize::from(r.upper)];
        let tangents: [usize; 2] = match r.axis {
            0 => [1, 2],
            1 => [0, 2],
            _ => [0, 1],
        };
        for cell in parent.extract_bezier().unwrap() {
            let inside = tangents.iter().enumerate().all(|(k, &a)| {
                le(r.domain[k][0], cell.domain[a][0]) && le(cell.domain[a][1], r.domain[k][1])
            });
            if cell.domain[r.axis][usize::from(r.upper)] != end || !inside {
                continue;
            }
            let deg = cell.block.degrees;
            let fixed = if r.upper { deg[r.axis] } else { 0 };
            let d = [deg[tangents[0]], deg[tangents[1]]];
            let comps: [Poly; 4] = std::array::from_fn(|m| {
                let mut b = Vec::new();
                for i in 0..=d[0] {
                    for j in 0..=d[1] {
                        let mut idx = [0usize; 3];
                        idx[r.axis] = fixed;
                        idx[tangents[0]] = i;
                        idx[tangents[1]] = j;
                        b.push(
                            cell.block.controls
                                [(idx[0] * (deg[1] + 1) + idx[1]) * (deg[2] + 1) + idx[2]][m],
                        );
                    }
                }
                Poly::from_bernstein(d, &b)
            });
            out.push(Face(comps));
        }
    }
    out
}

/// Cube 20 mm, vertical fillet r at the corner (20, 0), cap fillet r on the
/// whole top contour (z = 20): the corner sphere has centre
/// (20 - r, r, 20 - r) and radius r; the straight cap edges carry
/// cylinders of radius r.
#[test]
fn three_equal_fillets_meet_on_an_exact_sphere_tangent_to_three_cylinders() {
    for r in [1i64, 2] {
        let body = cube_with_three_fillets(r as i128);
        let (cx, cy, cz) = (20 - r, r, 20 - r);
        let sphere = |f: &Face| f.quadric([Some(cx), Some(cy), Some(cz)], r).is_zero();
        // Cap fillet cylinders along the four straight top edges.
        let cylinders: [(&str, [Option<i64>; 3]); 4] = [
            ("y=0 edge", [None, Some(r), Some(cz)]),
            ("x=20 edge", [Some(20 - r), None, Some(cz)]),
            ("y=20 edge", [None, Some(20 - r), Some(cz)]),
            ("x=0 edge", [Some(r), None, Some(cz)]),
        ];
        let mut spheres = 0;
        let mut others = 0;
        let mut seams = [false; 3]; // y=0 cylinder, x=20 cylinder, vertical fillet
        for face in faces(&body, "cap_fillet") {
            let on_sphere = sphere(&face);
            let on_cylinders = cylinders
                .iter()
                .filter(|(_, c)| face.quadric(*c, r).is_zero())
                .count();
            assert!(
                on_sphere as usize + on_cylinders >= 1,
                "r {r}: a cap fillet face is neither the corner sphere nor a straight-edge cylinder"
            );
            if !on_sphere {
                others += 1;
                continue;
            }
            spheres += 1;
            // Tangency: the sphere gradient 2 (x - cx, y - cy, z - cz) equals
            // the gradient of the y=0 cylinder where x = cx, of the x=20
            // cylinder where y = cy, of the vertical fillet cylinder
            // (x - cx)^2 + (y - cy)^2 = r^2 where z = cz.
            for curve in face.boundaries() {
                let lin = |k: usize, c: i64| curve[k].lin(1, &curve[3], -c).is_zero();
                if lin(0, cx) {
                    seams[0] = true;
                }
                if lin(1, cy) {
                    seams[1] = true;
                }
                if lin(2, cz) {
                    seams[2] = true;
                }
            }
        }
        assert!(spheres > 0, "r {r}: no spherical corner face");
        assert!(
            others > 0,
            "r {r}: the straight cap edges must carry cylinders"
        );
        assert_eq!(
            seams, [true; 3],
            "r {r}: the sphere must meet the three cylinders on their tangency seams"
        );
    }
}
