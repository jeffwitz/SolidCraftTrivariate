//! Direct partial-face constraints versus a derived conforming partition on one body.
use super::*;
use crate::{
    extracted_space::{assemble_elements, AxisExtraction, ExtractedElement},
    face_constraints::{nested_constraints, FaceNet, Span},
};

const O: Orientation = Orientation {
    swap: false,
    flip_first: false,
    flip_second: false,
};

fn body_with_junction() -> NurbsBody {
    // All three NURBS volumes have degree two, one span and unit weights.
    let parents: Vec<_> = [(0, 0, 2), (2, 0, 1), (2, 2, 1)]
        .into_iter()
        .enumerate()
        .map(|(i, (x, y, dy))| {
            NurbsVolume::from_bezier(&BracketBlock {
                id: format!("p{i}"),
                degrees: [2; 3],
                controls: (0..27)
                    .map(|d| [x + d / 9, y + dy * ((d / 3) % 3), d % 3, 1])
                    .collect(),
            })
            .unwrap()
        })
        .collect();
    let mut interfaces = Vec::new();
    for i in 1..=2 {
        let mut first = side(&parents[0].id, 0, true);
        first.domain[0] = [
            Ratio::new(i as i128 - 1, 2).unwrap(),
            Ratio::new(i as i128, 2).unwrap(),
        ];
        interfaces.push(VolumeInterface {
            first,
            second: side(&parents[i].id, 0, false),
            orientation: O,
        });
    }
    interfaces.push(VolumeInterface {
        first: side(&parents[1].id, 1, true),
        second: side(&parents[2].id, 1, false),
        orientation: O,
    });
    let mut boundary_regions = Vec::new();
    for p in &parents {
        for axis in 0..3 {
            for upper in [false, true] {
                let r = side(&p.id, axis, upper);
                if interfaces
                    .iter()
                    .flat_map(|x| [&x.first, &x.second])
                    .any(|s| s.parent_id == r.parent_id && s.axis == axis && s.upper == upper)
                {
                    continue;
                }
                let feature = if axis != 0 {
                    "wall"
                } else if upper {
                    "load"
                } else {
                    "clamp"
                };
                boundary_regions.push(DesignBoundaryRegion {
                    region: r,
                    feature: feature.into(),
                    metadata: object([]),
                    lineage: Json::Null,
                });
            }
        }
    }
    NurbsBody {
        parents,
        interfaces,
        boundary_regions,
        embedded_edges: vec![],
    }
}

#[test]
fn axial_load_transmitted_across_a_partial_q2_trace() {
    let body = body_with_junction();
    let original = body.to_json();
    let job=parse(r#"{"schema":"solidcraft_mechanical_job_v1","material":{"young_mpa":1000,"poisson":0},"formulation":"displacement","order":4,"plan":{"schema":"adaptive_refinement_plan_v1","max_cells":4,"max_depth":0,"steps":[]},"supports":[{"select":{"feature":"clamp"},"components":[0,1,2]}],"loads":[{"select":{"feature":"load"},"vector_mpa":[2,0,0]}]}"#).unwrap();
    let c = solve_body(&body, &job, Some(SingularQuadrature::Auto), false, 0).unwrap();
    let mut ids = BTreeMap::new();
    let mut elements = Vec::new();
    for (p, parent) in body.parents.iter().enumerate() {
        let dofs = parent
            .controls
            .iter()
            .map(|h| {
                // Full join between the two fine elements. Keep their interface
                // with the coarse chart entirely separate until strong restriction.
                let n = ids.len();
                *ids.entry((p == 0, *h)).or_insert(n)
            })
            .collect();
        elements.push(ExtractedElement {
            axes: std::array::from_fn(|_| AxisExtraction {
                degree: 2,
                basis_count: 3,
                row_offsets: vec![0, 1, 2, 3],
                columns: vec![0, 1, 2],
                coefficients: vec![Ratio::one(); 3],
            }),
            dofs,
            field_weights: vec![1.; 27],
            geometry_controls: parent
                .controls
                .iter()
                .map(|h| h.map(|n| n as f64))
                .collect(),
        });
    }
    let assembly = assemble_elements(&elements, ids.len(), 1000., 0., 4).unwrap();
    let face = |p: usize, r: std::ops::Range<usize>| FaceNet {
        degrees: [2, 2],
        controls: body.parents[p].controls[r].to_vec(),
    };
    let mut equations = BTreeMap::new();
    let mut force = vec![0.; 3 * ids.len()];
    for (p, span) in [(1, Span::Lower), (2, Span::Upper)] {
        let rows =
            nested_constraints(&face(0, 18..27), &face(p, 0..9), [span, Span::Full], O).unwrap();
        for (i, mut row) in rows.into_iter().enumerate() {
            for (j, _) in &mut row.terms {
                *j = elements[0].dofs[18 + *j]
            }
            if let Some(other) = equations.insert(elements[p].dofs[i], row.clone()) {
                assert_eq!(row, other)
            }
            // A Q2 tensor Bernstein function integrates to 1/9 on the face.
            force[3 * elements[p].dofs[18 + i]] += 2. * 4. / 9.;
        }
    }
    let prescribed = elements[0].dofs[..9]
        .iter()
        .map(|&i| (i, Ratio::zero()))
        .collect::<Vec<_>>();
    let lift = resolve(
        ids.len(),
        &equations.into_iter().collect::<Vec<_>>(),
        &prescribed,
    )
    .unwrap();
    let b = solve_constrained(&assembly.stiffness, [&lift; 3], &force, 1e-12, 20000).unwrap();
    // Exact u=(traction*x/E,0,0). Material cross-section 8 mm² and length 4 mm.
    let energy = 0.5 * 2. * 8. * (2. * 4. / 1000.);
    for ((_, h), i) in ids {
        for (j, target) in [0.002 * h[0] as f64, 0., 0.].into_iter().enumerate() {
            assert!((b.displacement_mm[3 * i + j] - target).abs() < 1e-10);
        }
    }
    for cell in c.field("sampled_cells").unwrap().items().unwrap() {
        let patch = cell.field("patch").unwrap().number::<usize>().unwrap();
        let x0 = body.parents[patch].controls[0][0] as f64;
        for (i, u) in cell
            .field("u_mm")
            .unwrap()
            .items()
            .unwrap()
            .iter()
            .enumerate()
        {
            let got = vector(u).unwrap();
            let x = x0 + (i / 9) as f64;
            assert!(norm([got[0] - 0.002 * x, got[1], got[2]]) < 1e-10);
        }
    }
    let reaction = vector(c.field("reaction_force_n").unwrap()).unwrap();
    assert!(norm([reaction[0] + 16., reaction[1], reaction[2]]) < 1e-9);
    let c_energy = c
        .field("strain_energy_n_mm")
        .unwrap()
        .number::<f64>()
        .unwrap();
    assert!((c_energy - energy).abs() < 1e-10);
    assert!((b.strain_energy_n_mm - energy).abs() < 1e-10);
    assert_eq!(c.field("cells").unwrap().number::<usize>().unwrap(), 4);
    assert_eq!(body.to_json(), original);
    println!("partial B: {} free DOFs, energy {:.15}; conforming C: {} free DOFs, energy {:.15}; analytical energy {energy} N mm",
        b.reduced_values.len(),b.strain_energy_n_mm,c.field("free_dofs").unwrap(),c_energy);
}
