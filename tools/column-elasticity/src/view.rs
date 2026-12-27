//! Display samples only. This grid is never a solver mesh or a new design.
use super::*;
use std::fmt::Write;

#[derive(Default)]
struct Grid {
    x: String,
    u: String,
    hex: String,
    points: usize,
    cells: usize,
}

impl Grid {
    fn append(&mut self, field: &adaptive::Field, i: usize, k: usize) -> Result<()> {
        let patch = &field.patches[i];
        let slab = &field.slabs[k];
        let [nx, ny] = patch.n.map(|n| 2 * n);
        let nz = slab.n;
        let width = nx + 1;
        let plane = width * (ny + 1);
        let start = self.points;
        self.points += plane * (nz + 1);
        if self.points > 2_000_000 {
            return Err("display grid budget".into());
        }
        for z in 0..=nz {
            let t = z as f64 / nz as f64;
            let h = slab.z[0] + t * (slab.z[1] - slab.z[0]);
            for y in 0..=ny {
                for x in 0..=nx {
                    let s = patch.sample([x as f64 / nx as f64, y as f64 / ny as f64])?;
                    let (u, _) = field.at(i, &s, k, t)?;
                    writeln!(self.x, "{} {} {}", s.xy[0], s.xy[1], h)?;
                    writeln!(self.u, "{} {} {}", u[0], u[1], u[2])?;
                    if x < nx && y < ny && z < nz {
                        let j = start + z * plane + y * width + x;
                        for b in [j, j + plane] {
                            write!(self.hex, "{} {} {} {} ", b, b + 1, b + width + 1, b + width)?;
                        }
                        self.cells += 1;
                    }
                }
            }
        }
        Ok(())
    }

    fn xml(self) -> Result<String> {
        if self.cells == 0 {
            return Err("empty displacement field".into());
        }
        let mut offsets = String::new();
        for j in 1..=self.cells {
            write!(offsets, "{} ", 8 * j)?;
        }
        Ok(format!(
            r#"<?xml version="1.0"?>
<VTKFile type="UnstructuredGrid" version="0.1" byte_order="LittleEndian">
<UnstructuredGrid><Piece NumberOfPoints="{}" NumberOfCells="{}">
<PointData Vectors="u"><DataArray type="Float64" Name="u" NumberOfComponents="3" format="ascii">{}</DataArray></PointData>
<Points><DataArray type="Float64" NumberOfComponents="3" format="ascii">{}</DataArray></Points>
<Cells>
<DataArray type="Int32" Name="connectivity" format="ascii">{}</DataArray>
<DataArray type="Int32" Name="offsets" format="ascii">{}</DataArray>
<DataArray type="UInt8" Name="types" format="ascii">{}</DataArray>
</Cells></Piece></UnstructuredGrid></VTKFile>"#,
            self.points,
            self.cells,
            self.u,
            self.x,
            self.hex,
            offsets,
            "12 ".repeat(self.cells)
        ))
    }
}

pub(crate) fn render(field: &adaptive::Field) -> Result<String> {
    let mut grid = Grid::default();
    for (i, c) in field.cells.iter().enumerate() {
        for (k, l) in field.slabs.iter().enumerate() {
            if real(&c.z[0]) <= l.z[0] && l.z[1] <= real(&c.z[1]) {
                grid.append(field, i, k)?;
            }
        }
    }
    grid.xml()
}

pub fn export(field: &adaptive::Field, path: &str) -> Result<()> {
    use std::io::Write;
    let xml = render(field)?;
    std::fs::OpenOptions::new()
        .write(true)
        .create_new(true)
        .open(path)?
        .write_all(xml.as_bytes())?;
    Ok(())
}
