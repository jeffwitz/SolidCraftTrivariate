//! Ruled stations. A fixed slot partition and identical homogeneous
//! gauges at every height make the physical correspondence explicit.
mod layout;
mod polygon;
mod rails;
mod transfer;
use super::*;
use crate::{
    exact::{planar::Point, regular},
    json::Json,
    nurbs_body::{assembly, geometry, DesignBoundaryRegion},
    nurbs_volume::NurbsVolume,
};
use layout::Profile;

#[derive(Debug, Clone)]
pub struct Level {
    pub height: Q,
    pub section: Json,
    /// Cyclic corner shift from the authored seam (lower-left for rectangle-only lofts).
    pub shift: usize,
}

struct Chart {
    planes: Vec<Vec<[Q; 3]>>,
    // Semantic side, upper flag and one source per design level.
    edges: Vec<(usize, bool, Vec<String>)>,
}
impl Chart {
    fn parent(
        &self,
        id: String,
        levels: &[Level],
        f: &Frame,
        clock: &[Ratio],
    ) -> Result<NurbsVolume> {
        let m = self.planes[0].len();
        if self
            .planes
            .iter()
            .any(|p| p.len() != m || p.iter().zip(&self.planes[0]).any(|(a, b)| a[2] != b[2]))
        {
            return Err("inconsistent loft gauges".into());
        }
        let mut net = vec![];
        for i in 0..m {
            for (p, l) in self.planes.iter().zip(levels) {
                let [x, y, w] = &p[i];
                let mut h = [Q::zero(), Q::zero(), Q::zero(), w.clone()];
                for (k, v) in h[..3].iter_mut().enumerate() {
                    *v = (&f.origin[k] + &f.axes[2][k] * &l.height) * w
                        + &f.axes[0][k] * x
                        + &f.axes[1][k] * y;
                }
                net.push(h);
            }
        }
        let clamped = |size| [vec![Ratio::zero(); size], vec![Ratio::one(); size]].concat();
        let mut axial = vec![Ratio::zero()];
        axial.extend_from_slice(clock);
        axial.push(Ratio::one());
        Ok(NurbsVolume {
            id,
            degrees: [1, m / 2 - 1, 1],
            shape: [2, m / 2, levels.len()],
            knots: [clamped(2), clamped(m / 2), axial],
            controls: encode_homogeneous_q(&net)?,
        })
    }
}

fn core(profiles: &[Profile], levels: &[Level], boundary: bool) -> Chart {
    let planes = profiles
        .iter()
        .zip(levels)
        .map(|(p, l)| {
            [0, 3, 1, 2]
                .map(|i| {
                    let [x, y] = p.corner(i + l.shift);
                    [x, y, Q::one()]
                })
                .into()
        })
        .collect();
    let mut edges = vec![];
    if boundary {
        for (k, (axis, upper)) in [(1, false), (0, true), (1, true), (0, false)]
            .into_iter()
            .enumerate()
        {
            edges.push((
                axis,
                upper,
                profiles
                    .iter()
                    .zip(levels)
                    .map(|(p, l)| p.ids[(k + l.shift) % 4].clone())
                    .collect(),
            ));
        }
    }
    Chart { planes, edges }
}

fn collar(
    inner: &[Profile],
    outer: &[Profile],
    stock: &Profile,
    hole: bool,
    internal: bool,
) -> Result<Vec<Chart>> {
    let curved = inner.iter().chain(outer).any(|p| p.round);
    let mut charts = vec![];
    for k in 0..4 {
        let mut planes = vec![];
        for (a, b) in inner.iter().zip(outer) {
            let mut plane = rails::edge(a, k, curved)?;
            plane.extend(rails::edge(b, k, curved)?);
            planes.push(plane);
        }
        let mut edges = vec![];
        if hole {
            edges.push((0, false, inner.iter().map(|p| p.ids[k].clone()).collect()))
        }
        let axis = 1 - k % 2;
        let side = usize::from(matches!(k, 1 | 2));
        if !internal || outer[0].bounds[side][axis] == stock.bounds[side][axis] {
            edges.push((0, true, outer.iter().map(|p| p.ids[k].clone()).collect()));
        }
        charts.push(Chart { planes, edges });
    }
    Ok(charts)
}

fn charts(rows: &[Vec<Profile>], levels: &[Level]) -> Result<Vec<Chart>> {
    let count = rows[0].len();
    if rows.iter().any(|r| r.len() != count) {
        return Err("loft contour count changed".into());
    }
    let outer = rows.iter().map(|l| l[0].clone()).collect::<Vec<_>>();
    if count == 1 && outer.iter().all(|p| !p.round) {
        return Ok(vec![core(&outer, levels, true)]);
    }
    if levels.iter().any(|l| l.shift != 0) {
        return Err("forced shift requires a solid rectangular contour".into());
    }
    if count == 1 {
        let inner = outer
            .iter()
            .map(|p| {
                let c = p.centre();
                let mut a = p.clone();
                a.round = false;
                for e in &mut a.bounds {
                    for i in 0..2 {
                        e[i] = (&c[i] + &e[i]) / n(2)
                    }
                }
                a
            })
            .collect::<Vec<_>>();
        let mut maps = collar(&inner, &outer, &outer[0], false, false)?;
        maps.push(core(&inner, levels, false));
        return Ok(maps);
    }
    let slots = if count > 2 {
        layout::slots(rows)?
    } else {
        vec![]
    };
    let mut maps = vec![];
    for i in 1..count {
        let inner = rows.iter().map(|l| l[i].clone()).collect::<Vec<_>>();
        let border = if count == 2 {
            outer.clone()
        } else {
            vec![slots[i].clone(); rows.len()]
        };
        for (a, b) in inner.iter().zip(&border) {
            if (0..2).any(|d| a.bounds[0][d] <= b.bounds[0][d] || a.bounds[1][d] >= b.bounds[1][d])
            {
                return Err("indeterminate: insufficient loft collar separation".into());
            }
        }
        maps.extend(collar(&inner, &border, &outer[0], true, count > 2)?);
    }
    Ok(maps)
}

fn assemble(charts: &[Chart], parents: Vec<NurbsVolume>, clock: &[Ratio]) -> Result<NurbsBody> {
    let mut boundary_regions = vec![];
    let mut internal = vec![];
    for (p, map) in parents.iter().zip(charts) {
        for piece in geometry::pieces(p)? {
            let r = &piece.region;
            let feature = if r.axis == 2 {
                if r.upper {
                    "end".to_string()
                } else {
                    "start".to_string()
                }
            } else if let Some((_, _, ids)) = map
                .edges
                .iter()
                .find(|(axis, upper, _)| (*axis, *upper) == (r.axis, r.upper))
            {
                let i = clock
                    .iter()
                    .position(|v| v == &r.domain[1][0])
                    .ok_or("unknown loft segment")?;
                format!("wall/{i}/{}/{}", ids[i], ids[i + 1])
            } else {
                internal.push(piece);
                continue;
            };
            boundary_regions.push(DesignBoundaryRegion {
                region: piece.region,
                lineage: Json::String(feature.clone()),
                feature,
                metadata: Json::Object(Default::default()),
            });
        }
    }
    let interfaces = assembly::incidence(&parents, &internal)?;
    let body = NurbsBody {
        parents,
        interfaces,
        boundary_regions,
        embedded_edges: vec![],
    };
    body.validate_structure()?;
    body.validate_interface_orientation()?;
    Ok(body)
}

/// Straight generators in physical height. The third column includes
/// transverse shear: a positive planar determinant alone is not quality.
pub fn loft(f: &Frame, levels: &[Level]) -> Result<Solid> {
    f.validate()?;
    if levels.len() < 2
        || levels.len() > spline::MAX_EXTRACTED_CELLS + 1
        || levels.windows(2).any(|w| w[0].height >= w[1].height)
    {
        return Err("invalid loft levels or corner shift".into());
    }
    let clock = (0..levels.len())
        .map(|i| Ratio::new(i as i128, (levels.len() - 1) as i128))
        .collect::<std::result::Result<Vec<_>, _>>()?;
    let rows = levels
        .iter()
        .map(|l| layout::profiles(&l.section))
        .collect::<Result<Vec<_>>>();
    let moving_plate = rows.as_ref().is_ok_and(|rows| {
        rows[0].len() > 2
            && rows.iter().all(|l| !l[0].round)
            && rows.iter().any(|l| l[0].bounds != rows[0][0].bounds)
    });
    let polygonal = rows.is_err() || moving_plate;
    let maps = match rows {
        Ok(_) if moving_plate => polygon::charts(levels)?,
        Ok(rows) => {
            if levels.iter().any(|l| l.shift >= 4) {
                return Err("invalid rectangular shift".into());
            }
            charts(&rows, levels)?
        }
        Err(_) => {
            if let Some(solid) = transfer::lift(f, levels, &clock)? {
                return Ok(solid);
            }
            polygon::charts(levels)?
        }
    };
    let mut parents = vec![];
    let mut quality = Quality::Certified;
    for (i, map) in maps.iter().enumerate() {
        let parent = map.parent(format!("loft/{i}"), levels, f, &clock)?;
        certify(&parent, &mut quality)?;
        parents.push(parent);
    }
    let mut body = assemble(&maps, parents, &clock)?;
    if polygonal {
        // Incidence discovers links by physical corner keys. Motion can
        // permute those keys without changing any neighbour. Polygon charts
        // have complete sides, uniquely identified by parent and domain.
        body.interfaces.sort_by(|a, b| {
            let x = &a.first;
            let y = &b.first;
            (&x.parent_id, x.axis, x.upper, x.domain).cmp(&(
                &y.parent_id,
                y.axis,
                y.upper,
                y.domain,
            ))
        });
    }
    Ok(Solid {
        matrix_error_mm: Q::zero(),
        body,
        segment_knots: clock,
        quality,
    })
}

fn certify(parent: &NurbsVolume, quality: &mut Quality) -> Result<()> {
    for cell in parent
        .extract_bezier()
        .map_err(|_| "loft extraction failed")?
    {
        let b = cell.block;
        if regular::certify(
            b.degrees,
            &b.controls,
            &Q::from_integer(SHARED_MAX_KAPPA.into()),
        )
        .is_err()
        {
            regular::positive(b.degrees, &b.controls)?;
            *quality = Quality::Indeterminate;
        }
    }
    Ok(())
}
