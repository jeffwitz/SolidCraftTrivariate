use super::*;
use crate::{
    bracket::BracketBlock,
    exact::{
        bezier::Q,
        frame::{difference, PlanarFrame, Point3},
        projective::rational_tensor_equal,
        vector::{dot3_q, encode_homogeneous_q},
    },
    nurbs_volume::NurbsVolume,
};
use num_traits::{One, Zero};
use std::collections::BTreeSet;

#[derive(Clone, Debug)]
pub(crate) struct Cell {
    pub id: String,
    pub quad: [Point3; 4],
    pub delta: Point3,
    pub owners: BTreeSet<String>,
    pub original: bool,
}

pub(crate) fn point(h: [i64; 4]) -> Point3 {
    std::array::from_fn(|a| Q::new(h[a].into(), h[3].into()))
}
pub(crate) fn add(a: &Point3, b: &Point3) -> Point3 {
    std::array::from_fn(|k| &a[k] + &b[k])
}
pub(crate) fn edge_key(a: Point3, b: Point3) -> [Point3; 2] {
    let mut key = [a, b];
    key.sort();
    key
}

impl Cell {
    pub fn from_parent(parent: &NurbsVolume) -> std::result::Result<Self, &'static str> {
        let views = parent
            .extract_bezier()
            .map_err(|_| "source parent extraction failed")?;
        let [view] = views.as_slice() else {
            return Err("legacy preparation expects one source cell per parent");
        };
        let block = &view.block;
        let [p, q, r] = block.degrees;
        let at = |i, j, k| point(block.controls[(i * (q + 1) + j) * (r + 1) + k]);
        let quad = [at(0, 0, 0), at(p, 0, 0), at(p, q, 0), at(0, q, 0)];
        let delta = difference(&at(0, 0, r), &quad[0]);
        if delta.iter().all(Zero::is_zero) {
            return Err("zero extrusion direction");
        }
        for (corner, [i, j]) in [[0, 0], [p, 0], [p, q], [0, q]].into_iter().enumerate() {
            if difference(&at(i, j, r), &quad[corner]) != delta {
                return Err("nontranslational tensor cell");
            }
        }
        let frame = PlanarFrame::new(
            quad[0].clone(),
            difference(&quad[1], &quad[0]),
            difference(&quad[3], &quad[0]),
        )?;
        frame.coordinates(&quad[2])?;
        if dot3_q(&frame.normal(), &delta) <= Q::zero() {
            return Err("nonpositive prism orientation");
        }
        let cell = Self {
            id: parent.id.clone(),
            quad,
            delta,
            owners: BTreeSet::from([parent.id.clone()]),
            original: true,
        };
        let expected = cell.net();
        let actual = block
            .controls
            .iter()
            .map(|h| h.map(|n| Q::from_integer(n.into())))
            .collect::<Vec<_>>();
        if !rational_tensor_equal(block.degrees, &actual, [1, 1, 1], &expected)? {
            return Err("source cell is not an exact bilinear planar translation prism");
        }
        Ok(cell)
    }

    pub fn net(&self) -> Vec<[Q; 4]> {
        [0, 3, 1, 2]
            .into_iter()
            .flat_map(|i| {
                [false, true].into_iter().map(move |upper| {
                    let p = if upper {
                        add(&self.quad[i], &self.delta)
                    } else {
                        self.quad[i].clone()
                    };
                    std::array::from_fn(|a| if a == 3 { Q::one() } else { p[a].clone() })
                })
            })
            .collect()
    }
    pub fn block(&self) -> Result<BracketBlock> {
        Ok(BracketBlock {
            id: self.id.clone(),
            degrees: [1; 3],
            controls: encode_homogeneous_q(&self.net())
                .map_err(|e| PreparationError::ArithmeticOverflow(e.into()))?,
        })
    }
    pub fn corner(&self, key: &[Point3; 2]) -> Option<usize> {
        self.quad
            .iter()
            .position(|p| edge_key(p.clone(), add(p, &self.delta)) == *key)
    }
    pub fn rotate(&self, corner: usize) -> Self {
        let mut next = self.clone();
        next.quad = std::array::from_fn(|i| self.quad[(corner + i) % 4].clone());
        next
    }
}

#[derive(Clone, Debug)]
pub(crate) struct Target {
    pub pair: [String; 2],
    pub piece: usize,
    pub key: [Point3; 2],
    pub owners: BTreeSet<String>,
}

pub(crate) fn targets(census: &Json, model: &Json) -> Result<Vec<Target>> {
    let read = || -> std::result::Result<Vec<Target>, &'static str> {
        let origin = crate::edge_treatment_complex::frame_origin_z_mm(model)?;
        let mut targets = Vec::new();
        for chain in census.field("chains")?.items()? {
            if chain.field("class")?.text()? != "V" {
                continue;
            }
            let pair: [String; 2] = chain
                .field("design_faces")?
                .items()?
                .iter()
                .map(|v| v.text().map(str::to_owned))
                .collect::<std::result::Result<Vec<_>, _>>()?
                .try_into()
                .map_err(|_| "invalid source design pair")?;
            for segment in chain.field("segments")?.items()? {
                let points = segment
                    .field("endpoints_homogeneous")?
                    .items()?
                    .iter()
                    .map(|p| {
                        let row = p.items()?;
                        let w: i128 = row[3].number()?;
                        let mut point = std::array::from_fn(|_| Q::zero());
                        for a in 0..3 {
                            point[a] = Q::new(row[a].number::<i128>()?.into(), w.into());
                        }
                        point[2] += Q::from_integer(origin.into());
                        Ok(point)
                    })
                    .collect::<std::result::Result<Vec<_>, &'static str>>()?;
                let owners = segment
                    .field("incident_cells")?
                    .items()?
                    .iter()
                    .map(|v| v.field("block")?.text().map(str::to_owned))
                    .collect::<std::result::Result<_, _>>()?;
                targets.push(Target {
                    pair: pair.clone(),
                    piece: chain.field("piece_index")?.number()?,
                    key: edge_key(points[0].clone(), points[1].clone()),
                    owners,
                });
            }
        }
        Ok(targets)
    };
    read().map_err(|e| PreparationError::MissingLineage(e.into()))
}
