use solidcraft_trivariate::{
    json::parse,
    nurbs_body::{map_class::MapClass, NurbsBody},
    nurbs_volume::NurbsVolume,
};

// Single Bézier parents only. A pole is permitted solely along the outer
// wall's terminal edge. The classifier proves the collapse and the sign
// away from it; a different singular set or a missing proof is not enough.
fn certified(parent: &NurbsVolume) -> bool {
    let Ok(cells) = parent.extract_bezier() else {
        return false;
    };
    let [cell] = cells.as_slice() else {
        return false;
    };
    matches!(
        cell.map_class(),
        Ok(MapClass::Regular
            | MapClass::SimplePole([(0, true), (2, true)])
            | MapClass::QuadraticPole([(0, true), (2, true)]))
    )
}

fn main() {
    for p in std::env::args().skip(1) {
        let j = parse(&std::fs::read_to_string(&p).unwrap()).unwrap();
        let b = NurbsBody::from_json(&j).unwrap();
        eprintln!("{p}: {:?}", b.validate_structure().unwrap());
        b.validate_interface_orientation().unwrap();
        for v in &b.parents {
            assert!(certified(v), "uncertified terminal chart {}", v.id);
        }
        std::fs::write(format!("{p}.step"), b.export_step_split_edges().unwrap()).unwrap();
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use solidcraft_trivariate::bracket::BracketBlock;

    #[test]
    fn only_the_declared_terminal_pole_is_admissible() {
        // X=(u,v*f(u,w),w) has determinant f. Check orientation-preserving
        // axis permutations, translations and changes of scale.
        let mut state = 0x7e22_u32;
        for i in 0..50 {
            state = state.wrapping_mul(1664525).wrapping_add(1013904223);
            let scale = i64::from(1 + state % 31);
            let shift = i64::from(state >> 8);
            let check = |f: fn(i64, i64) -> i64| {
                let controls = (0..8)
                    .map(|j| {
                        let (u, v, w) = (j / 4, (j / 2) % 2, j % 2);
                        let mut p = [u, v * f(u, w), w];
                        p.rotate_left(i % 3);
                        [p[0] * scale + shift, p[1] * scale - shift, p[2] * scale, 1]
                    })
                    .collect();
                let b = BracketBlock {
                    id: "chart".into(),
                    degrees: [1; 3],
                    controls,
                };
                certified(&NurbsVolume::from_bezier(&b).unwrap())
            };
            assert!(check(|_, _| 1));
            assert!(check(|u, w| 2 - u - w));
            assert!(!check(|u, w| 1 + u - w));
            assert!(!check(|u, w| 1 - u - w));
        }
    }

    #[test]
    fn a_zero_on_the_right_edge_is_not_a_collapse() {
        // X=(u,v,2*(2-u)*w-w²): zero at u=w=1, but v still varies.
        let controls = (0..12)
            .map(|j| {
                let u = (j / 6) as i64;
                [u, ((j / 3) % 2) as i64, [0, 2 - u, 3 - 2 * u][j % 3], 1]
            })
            .collect();
        let b = BracketBlock {
            id: "contact".into(),
            degrees: [1, 1, 2],
            controls,
        };
        let p = NurbsVolume::from_bezier(&b).unwrap();
        assert!(matches!(
            p.extract_bezier().unwrap()[0].map_class(),
            Ok(MapClass::SimpleEdges(_))
        ));
        assert!(!certified(&p));
    }
}
