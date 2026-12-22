//! Source sketches and rigid placements, independent of any strip layout.
use solidcraft_trivariate::{
    analysis_rails::Entity,
    exact::bezier::Q,
    nurbs_cross::NurbsCurve2 as Curve,
    section_patches::{
        side_exit::{self, Certified, Request},
        PocketFrame,
    },
};

pub fn q(x: i64) -> Q {
    Q::from_integer(x.into())
}
#[derive(Copy, Clone)]
pub struct Placement {
    pub scale: i64,
    pub o: [i64; 3],
    pub axes: [[i64; 3]; 3],
    pub divisor: i64,
}
// x measures distance from the right wall. The opening enters the top.
pub const BASE: Placement = Placement {
    scale: 1,
    o: [60, 0, 60],
    axes: [[-1, 0, 0], [0, 1, 0], [0, 0, -1]],
    divisor: 1,
};
pub const PLACEMENTS: [Placement; 5] = [
    BASE,
    Placement {
        o: [75, 13, -21],
        ..BASE
    },
    Placement {
        axes: [[0, 0, -1], [-1, 0, 0], [0, 1, 0]],
        ..BASE
    },
    Placement {
        scale: 3,
        o: [180, 0, 180],
        ..BASE
    },
    Placement {
        scale: 2,
        o: [34, 17, -4],
        axes: [[-3, -4, 0], [-4, 3, 0], [0, 0, -5]],
        divisor: 5,
    },
];
impl Placement {
    pub fn frame(self) -> PocketFrame {
        let [x_axis, y_axis, normal] = self.axes.map(|v| v.map(|a| q(a) / q(self.divisor)));
        PocketFrame {
            origin: self.o.map(q),
            x_axis,
            y_axis,
            normal,
        }
    }
}
#[derive(Clone, Debug)]
pub struct Sketch {
    pub name: &'static str,
    pub arcs: Vec<Curve>,
    pub slope: Q,
}
pub fn segment(controls: Vec<[i64; 3]>) -> Curve {
    let n = controls.len();
    Curve {
        controls,
        degree: n - 1,
        knots: [vec![0; n], vec![1; n]].concat(),
    }
}

/// Periodic tangent data (x, y, dx/3, dy/3). The weights on either
/// side of each endpoint agree, retaining a smooth outline.
pub fn cubic(name: &'static str, nodes: &[[i64; 4]], w: [i64; 2], slope: Q) -> Sketch {
    let point = |x, y, d| [x * d, y * d, d];
    let arcs = nodes
        .iter()
        .zip(nodes.iter().cycle().skip(1))
        .map(|(&[a, b, h, k], &[x, y, i, j])| {
            segment(vec![
                point(a, b, w[0]),
                point(a + h, b + k, w[1]),
                point(x - i, y - j, w[1]),
                point(x, y, w[0]),
            ])
        })
        .collect();
    Sketch { name, arcs, slope }
}
pub fn freeform() -> Sketch {
    cubic(
        "freeform",
        &[
            [45, 30, 0, 4],
            [38, 41, -4, 1],
            [28, 39, -3, -1],
            [19, 40, -3, -1],
            [14, 30, 0, -5],
            [22, 18, 4, -1],
            [33, 20, 3, 1],
            [41, 20, 3, 1],
        ],
        [4, 5],
        q(3) / q(4),
    )
}
pub fn oval() -> Sketch {
    cubic(
        "oval",
        &[
            [43, 30, 0, 7],
            [29, 42, -7, 0],
            [16, 29, 0, -6],
            [27, 18, 7, 0],
        ],
        [1, 1],
        q(6) / q(5),
    )
}
pub fn round() -> Sketch {
    let mut quarter = vec![[11, 0, 1], [11, 11, 1], [0, 22, 2]];
    let mut arcs = vec![];
    for _ in 0..4 {
        arcs.push(segment(
            quarter
                .iter()
                .map(|[x, y, w]| [x + 30 * w, y + 30 * w, *w])
                .collect(),
        ));
        quarter = quarter.into_iter().map(|[x, y, w]| [-y, x, w]).collect();
    }
    Sketch {
        name: "circle",
        arcs,
        slope: q(1),
    }
}
impl Sketch {
    /// Encode the same joined Bézier spans as a single closed NURBS entity.
    pub fn single_spline(&self) -> Self {
        let mut single = self.clone();
        let mut c = single.arcs.remove(0);
        for (i, arc) in single.arcs.drain(..).enumerate() {
            assert_eq!(c.controls.last(), arc.controls.first());
            c.controls.extend_from_slice(&arc.controls[1..]);
            c.knots.pop();
            c.knots
                .extend(std::iter::repeat_n(i as i64 + 2, c.degree + 1));
        }
        single.arcs.push(c);
        single
    }

    pub fn build(&self, p: Placement) -> Result<Certified, &'static str> {
        self.construct(p, [60; 3], |r| side_exit::compile(r))
    }
    #[allow(dead_code)]
    pub fn oblique(&self, p: Placement) -> Result<Certified, &'static str> {
        self.oblique_box(p, [60; 3])
    }
    pub fn oblique_box(&self, p: Placement, size: [i64; 3]) -> Result<Certified, &'static str> {
        self.construct(p, size, |r| side_exit::compile_oblique(r))
    }
    #[allow(dead_code)]
    pub fn spatial(
        &self,
        p: Placement,
        size: [i64; 3],
        direction: [Q; 3],
    ) -> Result<Certified, &'static str> {
        self.construct(p, size, |r| {
            side_exit::compile_spatial(&side_exit::SpatialRequest {
                stock: r.stock,
                removal: r.removal,
                size: r.size.clone(),
                frame: r.frame,
                contour: r.contour,
                direction,
            })
        })
    }
    fn construct(
        &self,
        p: Placement,
        size: [i64; 3],
        compile: impl FnOnce(&Request<'_>) -> Result<Certified, &'static str>,
    ) -> Result<Certified, &'static str> {
        let mut curves = self.arcs.clone();
        for h in curves.iter_mut().flat_map(|c| &mut c.controls) {
            h[0] *= p.scale;
            h[1] *= p.scale;
        }
        let ids: Vec<_> = (0..curves.len()).map(|i| format!("curve-{i}")).collect();
        let contour: Vec<_> = curves
            .iter()
            .enumerate()
            .map(|(i, curve)| Entity {
                id: &ids[i],
                curve,
                events: &[],
            })
            .collect();
        compile(&Request {
            stock: "blank",
            removal: "passage",
            frame: &p.frame(),
            size: size.map(|d| q(p.scale * d)),
            slope: self.slope.clone(),
            contour: &contour,
        })
    }
}

pub fn generated() -> impl Iterator<Item = Sketch> {
    let mut state = 0x4515_e9d2_82f3_91c7u64;
    let mut next = move |n: u64| {
        state = state.wrapping_mul(6364136223846793005).wrapping_add(1);
        ((state >> 32) % n) as i64
    };
    (0..50).map(move |i| {
        let x = 29 + next(3);
        let y = 29 + next(3);
        let a = 11 + next(4);
        let b = 10 + next(5);
        let nodes = [
            [x + a, y + next(3) - 1, 0, 6 + next(2)],
            [x + next(3) - 1, y + b, -6 - next(2), 0],
            [x - a, y + next(3) - 1, 0, -6 - next(2)],
            [x + next(3) - 1, y - b, 6 + next(2), 0],
        ];
        let mut sketch = cubic(
            "generated",
            &nodes,
            [6, 5 + next(3)],
            q(8 + next(4)) / q(10),
        );
        if i % 2 != 0 {
            sketch.arcs.reverse();
            for c in &mut sketch.arcs {
                c.controls.reverse();
            }
        }
        sketch
    })
}
