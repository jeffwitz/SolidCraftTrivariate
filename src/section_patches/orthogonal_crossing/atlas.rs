//! The reference stations partition the complete stock. On every open rectangle
//! in XY either the well deletes the whole column or the blind cut removes
//! exactly its middle interval or all three intervals survive together.
use super::*;
use crate::{
    exact::{bezier, vector::encode_homogeneous_q},
    incidence::Orientation,
    json::object,
    nurbs_body::{codec::number, DesignBoundaryRegion},
    nurbs_interface::{BoundaryRegion, VolumeInterface},
    nurbs_volume::NurbsVolume,
    tolerance::SHARED_MAX_KAPPA,
};

type Index = [usize; 3];
type Stations = [Vec<Q>; 3];

// Every station moves as one function of x in this slab, including across
// voids. Fixed endpoints make the map continuous where a rail starts or ends.
struct Slab {
    rails: graph::Aligned,
    dx: Q,
    offset: usize,
    y: Vec<graph::Gap>,
    z: Vec<graph::Gap>,
}

fn stations<'a>(
    positions: &[Q],
    bounds: &[Q],
    tools: impl Iterator<Item = &'a Rectangle>,
) -> Result<Vec<graph::Rail>> {
    let mut rails = positions
        .iter()
        .map(|s| vec![[s.clone(), Q::one()]])
        .collect::<Vec<_>>();
    for tool in tools {
        let [a, b] = &tool.limits[0];
        if a > &bounds[0] || b < &bounds[1] {
            continue;
        }
        for (i, c) in tool.limits[1].iter().enumerate() {
            if let Some(net) = &tool.edges[&(1, i == 1)].graph {
                let at = positions
                    .binary_search(c)
                    .map_err(|_| "missing graph station")?;
                rails[at] = bezier::restrict(
                    net,
                    &((&bounds[0] - a) / (b - a)),
                    &((&bounds[1] - a) / (b - a)),
                )?;
            }
        }
    }
    Ok(rails)
}

impl Slab {
    fn new(design: &Design, planes: &Stations, i: usize) -> Result<Self> {
        let bounds = &planes[0][i..=i + 1];
        let mut input = stations(&planes[1], bounds, design.wells.iter())?;
        let offset = input.len();
        input.extend(stations(&planes[2], bounds, std::iter::once(&design.side))?);
        let rails = graph::Aligned::from_rails(&bounds[0], &bounds[1], &input)?;
        let gaps = |a, b| (a..b).map(|k| rails.gap(k)).collect::<Result<Vec<_>>>();
        let y = gaps(0, offset - 1)?;
        let z = gaps(offset, input.len() - 1)?;
        Ok(Self {
            rails,
            dx: &bounds[1] - &bounds[0],
            offset,
            y,
            z,
        })
    }
}

// Equal axial knot intervals preserve domains on dimension changes. At each
// x the interpolation is a product of two increasing piecewise linear maps.
fn column(design: &Design, slab: &Slab, [i, j, k]: Index, end: usize) -> Result<NurbsVolume> {
    let r = &slab.rails;
    let degree = r.w.len() - 1;
    let mut controls = vec![];
    for (t, w) in r.w.iter().enumerate() {
        for y in &r.values[j..=j + 1] {
            // The orthonormal local frame has zero origin.
            let [u, v, _] = design.basis.point(&[r.x[t].clone(), y[t].clone()]);
            for z in &r.values[slab.offset + k..=slab.offset + end] {
                controls.push([u.clone(), v.clone(), z[t].clone(), w.clone()]);
            }
        }
    }
    let cap = Q::from_integer(SHARED_MAX_KAPPA.into());
    for z in &slab.z[k..end] {
        graph::shape(&slab.dx, &slab.y[j], z, &cap)?;
    }
    let unit = native::knots(&[Q::zero(), Q::one()], 1)?;
    let breaks = (0..=end - k)
        .map(|t| Q::new(t.into(), (end - k).into()))
        .collect::<Vec<_>>();
    let knots = [
        native::knots(&[Q::zero(), Q::one()], degree)?,
        unit,
        native::knots(&breaks, 1)?,
    ];
    let volume = NurbsVolume::from_exact(
        format!("column/{i}/{j}/{k}"),
        [degree, 1, 1],
        knots,
        [degree + 1, 2, breaks.len()],
        &controls,
    )
    .map_err(|_| "crossing outside exact parent storage")?;
    // Certify the maps that will actually reach the solver, not just the
    // construction coordinates. Compare complete nets in common gauge.
    let cells = volume
        .extract_bezier()
        .map_err(|_| "crossing span extraction failed")?;
    if cells.len() != end - k {
        return Err("lost crossing span");
    }
    for (layer, cell) in cells.iter().enumerate() {
        let expected = controls
            .chunks_exact(breaks.len())
            .flat_map(|line| line[layer..=layer + 1].iter().cloned())
            .collect::<Vec<_>>();
        if cell.block.controls != encode_homogeneous_q(&expected)? {
            return Err("stored crossing span differs from certified map");
        }
    }
    Ok(volume)
}

#[derive(Clone, Copy, PartialEq)]
enum Tile {
    Solid(usize, usize),
    Well(usize),
    Blind,
}

struct Atlas<'a> {
    design: &'a Design,
    planes: Stations,
    tiles: BTreeMap<Index, Tile>,
    body: NurbsBody,
}

impl<'a> Atlas<'a> {
    fn new(design: &'a Design) -> Result<Self> {
        let mut planes: Stations = std::array::from_fn(|_| vec![]);
        for rect in std::iter::once(&design.stock).chain(&design.wells) {
            for (p, interval) in planes.iter_mut().zip(&rect.limits) {
                p.extend_from_slice(interval);
            }
        }
        planes[0].extend_from_slice(&design.side.limits[0]);
        planes[1].push(design.floor.clone());
        for p in &mut planes[..2] {
            p.sort();
            p.dedup()
        }
        planes[2].push(Q::zero());
        planes[2].extend_from_slice(&design.side.limits[1]);
        planes[2].push(design.height.clone());
        // Bound the *complete* arrangement, independent of any analysis budget.
        if planes
            .iter()
            .try_fold(1usize, |n, p| n.checked_mul(p.len() - 1))
            .is_none_or(|n| n > MAX_TILES)
        {
            return Err("crossing arrangement exceeds construction budget");
        }
        let body = NurbsBody {
            parents: vec![],
            interfaces: vec![],
            boundary_regions: vec![],
            embedded_edges: vec![],
        };
        Ok(Self {
            design,
            planes,
            tiles: BTreeMap::new(),
            body,
        })
    }

    fn fill(&mut self, slab: &Slab, i: usize, j: usize) -> Result<()> {
        // In the reference frame all cutter limits are stations. The strict
        // gap proof transports these inequalities over the entire slab.
        let covers = |axis: usize, index: usize, range: &Pair| {
            range[0] <= self.planes[axis][index] && self.planes[axis][index + 1] <= range[1]
        };
        let well = self
            .design
            .wells
            .iter()
            .position(|w| covers(0, i, &w.limits[0]) && covers(1, j, &w.limits[1]));
        let cut =
            covers(0, i, &self.design.side.limits[0]) && self.planes[1][j + 1] <= self.design.floor;
        let end = self.planes[2].len() - 1;
        let mut k = 0;
        while k < end {
            if let Some(w) = well {
                self.tiles.insert([i, j, k], Tile::Well(w));
                k += 1;
                continue;
            }
            if cut && k == 1 {
                self.tiles.insert([i, j, k], Tile::Blind);
                k += 1;
                continue;
            }
            let stop = if cut { k + 1 } else { end };
            let parent = column(self.design, slab, [i, j, k], stop)?;
            for t in k..stop {
                self.tiles
                    .insert([i, j, t], Tile::Solid(self.body.parents.len(), t - k));
            }
            self.body.parents.push(parent);
            k = stop;
        }
        Ok(())
    }

    fn region(&self, parent: usize, k: usize, axis: usize, upper: bool) -> Result<BoundaryRegion> {
        let volume = &self.body.parents[parent];
        let mut region =
            BoundaryRegion::whole(volume, axis, upper).map_err(|_| "invalid crossing side")?;
        if axis != 2 {
            region.domain[1] = [volume.knots[2][k + 1], volume.knots[2][k + 2]];
        }
        Ok(region)
    }

    fn connect(&mut self, index: Index, p: usize, k: usize) -> Result<()> {
        for axis in 0..3 {
            for upper in [false, true] {
                let mut other = index;
                let neighbour = if !upper && index[axis] == 0 {
                    None
                } else {
                    other[axis] = if upper {
                        index[axis] + 1
                    } else {
                        index[axis] - 1
                    };
                    self.tiles.get(&other).copied()
                };
                if let Some(Tile::Solid(q, l)) = neighbour {
                    if !upper || p == q {
                        continue;
                    }
                    self.body.interfaces.push(VolumeInterface {
                        first: self.region(p, k, axis, true)?,
                        second: self.region(q, l, axis, false)?,
                        orientation: Orientation {
                            swap: false,
                            flip_first: false,
                            flip_second: false,
                        },
                    });
                } else {
                    let face = self.region(p, k, axis, upper)?;
                    let owner = self.owner(index, face, neighbour)?;
                    self.body.boundary_regions.push(owner);
                }
            }
        }
        Ok(())
    }

    fn owner(
        &self,
        index: Index,
        region: BoundaryRegion,
        outside: Option<Tile>,
    ) -> Result<DesignBoundaryRegion> {
        let (axis, high) = (region.axis, region.upper);
        let d = self.design;
        let (source, role, feature, edge) = match outside {
            None if axis == 2 => {
                let cap = if high { "end" } else { "start" };
                (
                    &d.stock,
                    if high { "cap_end" } else { "cap_start" },
                    cap.into(),
                    None,
                )
            }
            None => (
                &d.stock,
                "lateral",
                format!("outer/{}", d.stock.name),
                Some((axis, high, 1 - axis)),
            ),
            Some(Tile::Well(i)) if axis != 2 => {
                let w = &d.wells[i];
                (
                    w,
                    "through_wall",
                    format!("feature/{}/wall", w.name),
                    Some((axis, !high, 1 - axis)),
                )
            }
            Some(Tile::Blind) if axis == 1 && !high => (
                &d.side,
                "pocket_floor",
                format!("feature/{}/floor", d.side.name),
                None,
            ),
            Some(Tile::Blind) if axis != 1 => (
                &d.side,
                "pocket_wall",
                format!("feature/{}/wall", d.side.name),
                Some((axis / 2, !high, 2 - axis)),
            ),
            _ => return Err("unresolved crossing face owner"),
        };
        let (id, metadata) = if let Some((normal, end, tangent)) = edge {
            let e = &source.edges[&(normal, end)];
            let [a, b] = &source.limits[1 - normal];
            let [u, v] = &e.parameters;
            let params = [0, 1]
                .map(|s| u + (&self.planes[tangent][index[tangent] + s] - a) * (v - u) / (b - a));
            // The input graph has affine abscissa. Keep its known sketch
            // direction even on planes where both tangents are affine.
            let metadata = object([
                ("source_parameter_axis", number(tangent)),
                (
                    "source_domain",
                    native::interval_domain(&e.entity, e.span, params)?,
                ),
            ]);
            (Some(e.entity.as_str()), metadata)
        } else {
            (None, object([]))
        };
        Ok(DesignBoundaryRegion {
            region,
            feature,
            lineage: native::lineage(&source.op, role, id),
            metadata,
        })
    }
}

pub(super) fn build(d: &Design) -> Result<NurbsBody> {
    let mut atlas = Atlas::new(d)?;
    for i in 0..atlas.planes[0].len() - 1 {
        let slab = Slab::new(d, &atlas.planes, i)?;
        for j in 0..atlas.planes[1].len() - 1 {
            atlas.fill(&slab, i, j)?;
        }
    }
    let material = atlas
        .tiles
        .iter()
        .filter_map(|(&idx, &tile)| match tile {
            Tile::Solid(p, k) => Some((idx, p, k)),
            _ => None,
        })
        .collect::<Vec<_>>();
    for (idx, p, k) in material {
        atlas.connect(idx, p, k)?;
    }
    atlas.body.validate_interface_orientation()?;
    Ok(atlas.body)
}
