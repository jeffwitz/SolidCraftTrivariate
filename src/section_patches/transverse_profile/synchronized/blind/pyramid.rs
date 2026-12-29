//! A simultaneous tip is 0 <= u,v <= s <= 1. Its diagonal gives two
//! tetrahedra. Barycentric subdivision groups the six flags at each
//! vertex into one regular trilinear chart. Use the same midpoints and
//! face centroids as on an ordinary tip. Continue the base quadrilaterals
//! across the rest of the strip so that there are no diagonal cracks.
use super::*;

type Point = [i32; 3];
const TETS: [[Point; 4]; 2] = [
    [[0, 0, 0], [1, 0, 0], [1, 1, 0], [1, 1, 1]],
    [[0, 0, 0], [1, 0, 0], [1, 1, 1], [1, 0, 1]],
];
fn centre(vertices: &[Point]) -> [Q; 3] {
    std::array::from_fn(|k| {
        Q::new(
            vertices.iter().map(|p| p[k]).sum::<i32>().into(),
            vertices.len().into(),
        )
    })
}
fn side<'a>(sides: [[Option<Side<'a>>; 2]; 2], vs: &[Point]) -> Option<Side<'a>> {
    for i in 0..2 {
        if vs.iter().all(|p| p[1 + i] == 0) {
            return sides[i][0];
        }
        if vs.iter().all(|p| p[1 + i] == p[0]) {
            return sides[i][1];
        }
    }
    None
}

impl<'a> Chart<'a> {
    pub(super) fn pyramid(
        &mut self,
        data: &[Vec<Q>; 5],
        right: bool,
        sides: [[Option<Side<'a>>; 2]; 2],
    ) -> Result<()> {
        for tet in TETS {
            for i in 0..4 {
                let mut v = tet;
                v.rotate_left(i);
                if (i % 2 == 1) != right {
                    v.swap(2, 3);
                }
                let mut map = [[None; 2]; 3];
                for j in 0..3 {
                    let mut face = v.to_vec();
                    face.remove(1 + j);
                    map[j][0] = side(sides, &face);
                }
                let corners = std::array::from_fn::<_, 8, _>(|mask| {
                    let mut selected = vec![v[0]];
                    for j in 0..3 {
                        if mask & (4 >> j) != 0 {
                            selected.push(v[1 + j]);
                        }
                    }
                    centre(&selected)
                });
                let net = lift(data, right, &corners)?;
                let knots = std::array::from_fn(|_| {
                    [vec![Ratio::zero(); 4], vec![Ratio::one(); 4]].concat()
                });
                let p = NurbsVolume::from_exact(
                    format!("sweep/{}", self.volumes.len()),
                    [3; 3],
                    knots,
                    [4; 3],
                    &net,
                )
                .map_err(|_| "simultaneous tip outside native storage")?;
                self.volumes.push(p);
                self.sides.push(map);
            }
        }
        Ok(())
    }

    pub(super) fn continue_base(
        &mut self,
        rows: &[Vec<Q>; 5],
        sides: [[Option<Side<'a>>; 2]; 2],
    ) -> Result<()> {
        for [_, p, q, r] in TETS {
            let tri = [p, q, r];
            for i in 0..3 {
                let [a, b, c] = [0, 1, 2].map(|j| tri[(i + j) % 3]);
                let quad = [centre(&[a]), centre(&[a, c]), centre(&[a, b]), centre(&tri)];
                let mut net = vec![];
                for (j, x) in rows[0].iter().enumerate() {
                    for v in &quad {
                        let [y, z] = [1, 3]
                            .map(|k| &rows[k][j] + &v[k / 2 + 1] * (&rows[k + 1][j] - &rows[k][j]));
                        net.push([x.clone(), y, z, Q::one()]);
                    }
                }
                parent(&mut self.volumes, [3, 1, 1], net)?;
                self.sides.push([
                    [None; 2],
                    [side(sides, &[a, c]), None],
                    [side(sides, &[a, b]), None],
                ]);
            }
        }
        Ok(())
    }
}

fn lift(data: &[Vec<Q>; 5], right: bool, corners: &[[Q; 3]; 8]) -> Result<Vec<[Q; 4]>> {
    let at = |i: usize| if right { data[0].len() - 1 - i } else { i };
    let tri = |j: usize| B::new([1; 3], corners.iter().map(|v| v[j].clone()).collect());
    let basis = |j: usize| {
        wedge::triangle_basis(
            tri(0)?,
            B::new([1; 3], corners.iter().map(|v| Q::one() - &v[0]).collect())?,
            tri(j)?,
        )
    };
    let (cube, u) = basis(1)?;
    let (_, v) = basis(2)?;
    let weight = |i: usize| Q::from_integer([1, 3, 3, 1][i].into());
    let mut net = vec![];
    for k in 0..cube[0].values.len() {
        let eval = |j: usize| {
            (0..4)
                .map(|i| &data[j][at(i)] * &cube[i].values[k] * weight(i))
                .sum::<Q>()
        };
        let interpolate = |j: usize, w: &[B]| {
            eval(j)
                + (1..4)
                    .map(|i| {
                        (&data[j + 1][at(i)] - &data[j][at(i)]) * &w[i - 1].values[k] * weight(i)
                    })
                    .sum::<Q>()
        };
        net.push([eval(0), interpolate(1, &u), interpolate(3, &v), Q::one()]);
    }
    Ok(net)
}
