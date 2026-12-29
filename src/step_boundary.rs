//! AP214 exchange of a certified rational B-rep with optional interior voids.

use crate::boundary_shell::ShellControl;
use crate::{
    boundary_shell::{boundary_shell, BoundaryShell},
    json::Json,
};
use std::fmt::Write as _;
mod revolved;
mod rims;
mod ruled;
pub(crate) use rims::write as write_native_rims;

/// Proleptic Gregorian UTC timestamp for the Part 21 exchange header.
#[cfg(not(all(target_arch = "wasm32", target_os = "unknown")))]
fn exchange_timestamp() -> Result<String, &'static str> {
    let seconds = std::time::SystemTime::now()
        .duration_since(std::time::UNIX_EPOCH)
        .map_err(|_| "STEP clock predates the Unix epoch")?
        .as_secs();
    let days = seconds / 86400;
    // Work in March-based 400-year cycles (146097 days).
    let day = days + 719468;
    let era = day / 146097;
    let doe = day % 146097;
    let yoe = (doe - doe / 1460 + doe / 36524 - doe / 146096) / 365;
    let doy = doe - (365 * yoe + yoe / 4 - yoe / 100);
    let mp = (5 * doy + 2) / 153;
    let month = (mp + 2) % 12 + 1;
    let year = yoe + era * 400 + u64::from(month <= 2);
    if year > 9999 {
        return Err("STEP date exceeds four-digit year");
    }
    let date = doy - (153 * mp + 2) / 5 + 1;
    Ok(format!(
        "{year:04}-{month:02}-{date:02}T{:02}:{:02}:{:02}Z",
        seconds / 3600 % 24,
        seconds / 60 % 60,
        seconds % 60
    ))
}

// The command-plugin ABI provides no clock. Use a deterministic exchange epoch.
#[cfg(all(target_arch = "wasm32", target_os = "unknown"))]
fn exchange_timestamp() -> Result<String, &'static str> {
    Ok("1970-01-01T00:00:00Z".into())
}

struct Writer {
    shared: Option<std::collections::BTreeMap<[u64; 3], usize>>,
    origin_z_mm: i64,
    local_origin: [i64; 3],
    next: usize,
    data: String,
}
impl Writer {
    fn entity(&mut self, value: String) -> usize {
        let id = self.next;
        self.next += 1;
        writeln!(self.data, "#{id} = {value};").unwrap();
        id
    }
}

fn number(value: f64) -> String {
    if value == 0.0 {
        "0.".to_owned()
    } else {
        format!("{value:.16E}")
    }
}
fn point4(mut h: [i128; 4], origin: [i64; 3]) -> Result<[f64; 3], &'static str> {
    if h[3] <= 0 {
        return Err("invalid_boundary_weight");
    }
    // Undo the temporary homogeneous translation before any binary64
    // conversion. All vertices, curve poles and surface poles use this path.
    for i in 0..3 {
        h[i] = i128::from(origin[i])
            .checked_mul(h[3])
            .and_then(|d| h[i].checked_add(d))
            .ok_or("boundary_coordinate_out_of_range")?;
    }
    let p = [
        h[0] as f64 / h[3] as f64,
        h[1] as f64 / h[3] as f64,
        h[2] as f64 / h[3] as f64,
    ];
    if p.iter().any(|x| !x.is_finite()) {
        return Err("boundary_coordinate_out_of_range");
    }
    Ok(p)
}
fn coord(p: [f64; 3]) -> String {
    format!("({},{},{})", number(p[0]), number(p[1]), number(p[2]))
}
fn step_text(s: &str) -> String {
    s.replace('\'', "''")
}
fn cartesian(w: &mut Writer, mut p: [f64; 3]) -> usize {
    p[2] += w.origin_z_mm as f64;
    // Share only identical presentation coordinates. VERTEX_POINT and
    // EDGE_CURVE retain their own identities even at coincident locations.
    let key = p.map(f64::to_bits);
    if let Some(id) = w.shared.as_ref().and_then(|m| m.get(&key)) {
        return *id;
    }
    let id = w.entity(format!("CARTESIAN_POINT('',{})", coord(p)));
    if let Some(m) = &mut w.shared {
        m.insert(key, id);
    }
    id
}
fn knots(degree: usize, n: usize) -> String {
    let mult = (0..=n)
        .map(|i| (degree + usize::from(i == 0 || i == n)).to_string())
        .collect::<Vec<_>>()
        .join(",");
    let values = (0..=n)
        .map(|i| format!("{i}."))
        .collect::<Vec<_>>()
        .join(",");
    format!("({mult}),({values})")
}
fn curve_entity<C: ShellControl>(
    w: &mut Writer,
    controls: &[[C; 4]],
    joined: Option<usize>,
) -> Result<usize, &'static str> {
    let degree = joined.unwrap_or_else(|| controls.len().saturating_sub(1));
    if degree == 0
        || degree > crate::exact::spline::MAX_DEGREE
        || controls.len() < 2
        || (controls.len() - 1) % degree != 0
        || controls.iter().any(|p| p[3].wide() <= 0)
    {
        return Err("unsupported_boundary_curve");
    }
    let unit_weights = joined.is_some() || ruled::balance_segment(controls);
    let max_weight = controls.iter().map(|p| p[3].wide()).max().unwrap() as f64;
    let mut poles = Vec::new();
    let mut weights = Vec::new();
    for p in controls {
        let xyz = point4(p.map(ShellControl::wide), w.local_origin)?;
        poles.push(cartesian(w, xyz));
        weights.push(number(if unit_weights {
            1.
        } else {
            p[3].wide() as f64 / max_weight
        }));
    }

    let pole_list = poles
        .iter()
        .map(|id| format!("#{id}"))
        .collect::<Vec<_>>()
        .join(",");
    let entity = format!("(BOUNDED_CURVE() B_SPLINE_CURVE({degree},({pole_list}),.UNSPECIFIED.,.F.,.F.) B_SPLINE_CURVE_WITH_KNOTS({},.PIECEWISE_BEZIER_KNOTS.) CURVE() GEOMETRIC_REPRESENTATION_ITEM() RATIONAL_B_SPLINE_CURVE(({})) REPRESENTATION_ITEM(''))", knots(degree,(controls.len()-1)/degree), weights.join(","));
    Ok(w.entity(entity))
}
fn surface_entity(
    w: &mut Writer,
    face: &crate::boundary_shell::ShellFace,
    compact: bool,
) -> Result<usize, &'static str> {
    if compact && face.feature.starts_with("bore/") && face.feature.ends_with("/wall") {
        if let Ok(Some(c)) = crate::step_cylinder::cylinder_surface(face) {
            let real =
                |v: crate::constraint_system::Ratio| v.numerator() as f64 / v.denominator() as f64;
            let origin = cartesian(w, c.center.map(real));
            let axis = w.entity(format!("DIRECTION('',{})", coord(c.axis.map(f64::from))));
            let reference = w.entity(format!("DIRECTION('',{})", coord(c.reference.map(real))));
            let placement = w.entity(format!(
                "AXIS2_PLACEMENT_3D('',#{origin},#{axis},#{reference})"
            ));
            return Ok(w.entity(format!(
                "CYLINDRICAL_SURFACE('',#{placement},{})",
                number(real(c.radius))
            )));
        }
    }
    spline_surface(w, face)
}
fn spline_surface<C: ShellControl>(
    w: &mut Writer,
    face: &crate::boundary_shell::ShellFace<C>,
) -> Result<usize, &'static str> {
    let [du, dv] = face.degrees;
    let [nu, nv] = face.net_shape();
    if du > crate::exact::spline::MAX_DEGREE
        || dv > crate::exact::spline::MAX_DEGREE
        || face.controls.len() != nu * nv
    {
        return Err("unsupported_boundary_surface");
    }
    let controls = face.controls.chunks(nv).collect::<Vec<_>>();
    if face.controls.iter().any(|p| p[3].wide() <= 0) {
        return Err("invalid_boundary_weight");
    }
    let max_weight = face.controls.iter().map(|p| p[3]).max().unwrap();
    let gauge = ruled::Gauge::for_face(face, max_weight);
    let mut rows = Vec::new();
    let mut weight_rows = Vec::new();
    for (u, row) in controls.into_iter().enumerate() {
        let mut poles = Vec::new();
        let mut weights = Vec::new();
        for (v, p) in row.iter().enumerate() {
            let xyz = point4(p.map(ShellControl::wide), w.local_origin)?;
            poles.push(format!("#{}", cartesian(w, xyz)));
            weights.push(number(gauge.weight(u, v, p[3])));
        }
        rows.push(format!("({})", poles.join(",")));
        weight_rows.push(format!("({})", weights.join(",")));
    }
    let entity = match &face.knots {
        None => format!("(BOUNDED_SURFACE() B_SPLINE_SURFACE({du},{dv},({}),.UNSPECIFIED.,.F.,.F.,.F.) B_SPLINE_SURFACE_WITH_KNOTS(({},{}) ,({},{}) ,(0.,1.),(0.,1.),.PIECEWISE_BEZIER_KNOTS.) GEOMETRIC_REPRESENTATION_ITEM() RATIONAL_B_SPLINE_SURFACE(({})) REPRESENTATION_ITEM('') SURFACE())",
            rows.join(","), du+1,du+1,dv+1,dv+1,weight_rows.join(",")),
        Some(knots) => {
            // Distinct knots and multiplicities, as written by hosts.
            let spec = |k: &[crate::constraint_system::Ratio]| {
                let mut values: Vec<crate::constraint_system::Ratio> = Vec::new();
                let mut counts: Vec<usize> = Vec::new();
                for x in k {
                    if values.last() == Some(x) {
                        *counts.last_mut().unwrap() += 1;
                    } else {
                        values.push(*x);
                        counts.push(1);
                    }
                }
                let real = |v: &crate::constraint_system::Ratio| {
                    number(v.numerator() as f64 / v.denominator() as f64)
                };
                (
                    counts.iter().map(|c| c.to_string()).collect::<Vec<_>>().join(","),
                    values.iter().map(real).collect::<Vec<_>>().join(","),
                )
            };
            let ((mu, ku), (mv, kv)) = (spec(&knots[0]), spec(&knots[1]));
            format!("(BOUNDED_SURFACE() B_SPLINE_SURFACE({du},{dv},({}),.UNSPECIFIED.,.F.,.F.,.F.) B_SPLINE_SURFACE_WITH_KNOTS(({mu}),({mv}),({ku}),({kv}),.UNSPECIFIED.) GEOMETRIC_REPRESENTATION_ITEM() RATIONAL_B_SPLINE_SURFACE(({})) REPRESENTATION_ITEM('') SURFACE())",
                rows.join(","), weight_rows.join(","))
        }
    };
    Ok(w.entity(entity))
}

/// Serialize the audited boundary of `model` as a STEP AP214 manifold solid.
pub fn export_step(model: &Json) -> Result<String, &'static str> {
    let shell = boundary_shell(model)?;
    let source = model.field("source_model").unwrap_or(model);
    let compact = source
        .field("partition_plan")
        .and_then(|p| p.field("method"))
        .and_then(Json::text)
        == Ok(crate::orthogonal_sketch_json::COMPACT_METHOD);
    write_shell_in_frame(
        shell,
        compact,
        crate::edge_treatment_complex::frame_origin_z_mm(model)?,
    )
}

pub(crate) fn write_shell_in_frame(
    shell: BoundaryShell,
    compact: bool,
    origin_z_mm: i64,
) -> Result<String, &'static str> {
    write_presentation(&shell, compact, origin_z_mm, &Default::default())
}

pub(crate) fn write_grouped_planes(
    mut shell: BoundaryShell,
    owners: &[Option<String>],
    origin_z_mm: i64,
) -> Result<String, &'static str> {
    let planes = crate::host_planar_faces::group(&mut shell, owners)?;
    // Preserve exact edge spans; merged design edges currently break host p-curves.
    write_presentation(&shell, false, origin_z_mm, &planes)
}

pub(crate) fn write_presentation(
    shell: &BoundaryShell,
    compact: bool,
    origin_z_mm: i64,
    planes: &std::collections::BTreeMap<usize, crate::host_planar_faces::PlanePresentation>,
) -> Result<String, &'static str> {
    write_edges(shell, compact, origin_z_mm, planes, &[], false, [0; 3])
}

/// A temporary conforming shell, without analytic compaction or grouped
/// carriers. The integer frame belongs to the exchange view alone.
pub(crate) fn write_local_shell(
    shell: BoundaryShell,
    origin: [i64; 3],
) -> Result<String, &'static str> {
    write_edges(&shell, false, 0, &Default::default(), &[], false, origin)
}

fn write_edges(
    shell: &BoundaryShell,
    compact: bool,
    origin_z_mm: i64,
    planes: &std::collections::BTreeMap<usize, crate::host_planar_faces::PlanePresentation>,
    degrees: &[Option<usize>],
    share_points: bool,
    local_origin: [i64; 3],
) -> Result<String, &'static str> {
    write_tensor_edges(
        shell,
        origin_z_mm,
        planes,
        degrees,
        share_points,
        local_origin,
        |w, f| surface_entity(w, f, compact).map(|id| (id, true)),
    )
}

pub(crate) fn write_wide(
    shell: &BoundaryShell<i128>,
    planes: &std::collections::BTreeMap<usize, crate::host_planar_faces::PlanePresentation>,
) -> Result<String, &'static str> {
    write_tensor_edges(shell, 0, planes, &[], false, [0; 3], revolved::write)
}

fn write_tensor_edges<C: ShellControl>(
    shell: &BoundaryShell<C>,
    origin_z_mm: i64,
    planes: &std::collections::BTreeMap<usize, crate::host_planar_faces::PlanePresentation>,
    degrees: &[Option<usize>],
    share_points: bool,
    local_origin: [i64; 3],
    surface: impl Fn(
        &mut Writer,
        &crate::boundary_shell::ShellFace<C>,
    ) -> Result<(usize, bool), &'static str>,
) -> Result<String, &'static str> {
    let mut w = Writer {
        shared: share_points.then(std::collections::BTreeMap::new),
        origin_z_mm,
        local_origin,
        next: 11,
        data: String::new(),
    };
    let mut vertex_entities = Vec::new();
    for &h in &shell.vertices {
        let p = cartesian(&mut w, point4(h, local_origin)?);
        vertex_entities.push(w.entity(format!("VERTEX_POINT('',#{p})")));
    }
    let mut edge_refs = Vec::new();
    for edge in &shell.edges {
        let curve = curve_entity(
            &mut w,
            &edge.controls,
            degrees.get(edge_refs.len()).copied().flatten(),
        )?;
        let edge_curve = w.entity(format!(
            "EDGE_CURVE('',#{},#{},#{curve},.T.)",
            vertex_entities[edge.vertices[0]], vertex_entities[edge.vertices[1]]
        ));
        edge_refs.push(edge_curve);
    }
    let mut face_refs = Vec::new();
    let mut is_void = vec![false; shell.faces.len()];
    for component in shell.components.iter().skip(shell.exterior_count) {
        for &face in component {
            is_void[face] = true;
        }
    }
    for (face_index, face) in shell.faces.iter().enumerate() {
        // The oriented void wrapper reverses an independently outward-facing
        // closed shell. Source loops are already outward from the material.
        let reverse = is_void[face_index];
        let mut same_sense = face.same_sense ^ reverse;
        if face.loop_edges.len() < 3 {
            return Err("invalid_boundary_loop");
        }
        let mut oriented = Vec::new();
        for i in 0..face.loop_edges.len() {
            let (edge, forward) = if reverse {
                let (e, f) = face.loop_edges[face.loop_edges.len() - 1 - i];
                (e, !f)
            } else {
                face.loop_edges[i]
            };
            oriented.push(w.entity(format!(
                "ORIENTED_EDGE('',*,*,#{},.{}.)",
                edge_refs[edge],
                if forward { "T" } else { "F" }
            )));
        }
        let loop_id = w.entity(format!(
            "EDGE_LOOP('',({}))",
            oriented
                .iter()
                .map(|id| format!("#{id}"))
                .collect::<Vec<_>>()
                .join(",")
        ));
        // `split_raw_faces` has already oriented the loop to the topological
        // face boundary. `same_sense` only relates the surface normal to the
        // topological face normal; using it again here reverses the loop a
        // second time on half of the faces.
        let bound = w.entity(format!("FACE_OUTER_BOUND('',#{loop_id},.T.)"));
        let mut bounds = format!("#{bound}");
        let surface = if let Some(group) = planes.get(&face_index) {
            let (axis, positive) = group.normal;
            for hole in &group.holes {
                let mut oriented = Vec::with_capacity(hole.len());
                for i in 0..hole.len() {
                    let (edge, forward) = if reverse {
                        let (e, f) = hole[hole.len() - 1 - i];
                        (e, !f)
                    } else {
                        hole[i]
                    };
                    let reference = edge_refs[edge];
                    let sense = if forward { "T" } else { "F" };
                    let oe = w.entity(format!("ORIENTED_EDGE('',*,*,#{reference},.{sense}.)"));
                    oriented.push(format!("#{oe}"));
                }
                let wire = w.entity(format!("EDGE_LOOP('',({}))", oriented.join(",")));
                let inner = w.entity(format!("FACE_BOUND('',#{wire},.T.)"));
                write!(bounds, ",#{inner}").unwrap();
            }
            let origin = cartesian(
                &mut w,
                point4(face.controls[0].map(ShellControl::wide), local_origin)?,
            );
            let mut n = [0.; 3];
            n[axis] = if positive { 1. } else { -1. };
            let mut r = [0.; 3];
            r[(axis + 1) % 3] = 1.;
            let normal = w.entity(format!("DIRECTION('',{})", coord(n)));
            let reference = w.entity(format!("DIRECTION('',{})", coord(r)));
            let placement = w.entity(format!(
                "AXIS2_PLACEMENT_3D('',#{origin},#{normal},#{reference})"
            ));
            w.entity(format!("PLANE('',#{placement})"))
        } else {
            let (support, agrees) = surface(&mut w, face)?;
            same_sense ^= !agrees;
            support
        };
        let label = step_text(&format!("{}:{}:{}", face.feature, face.block, face.side));
        face_refs.push(w.entity(format!(
            "ADVANCED_FACE('{label}',({bounds}),#{surface},.{}.)",
            if same_sense { "T" } else { "F" }
        )));
    }
    let closed = shell
        .components
        .iter()
        .map(|component| {
            let members = component
                .iter()
                .map(|&i| format!("#{}", face_refs[i]))
                .collect::<Vec<_>>()
                .join(",");
            w.entity(format!("CLOSED_SHELL('',({members}))"))
        })
        .collect::<Vec<_>>();
    let outer = closed[0];
    let solids = if closed.len() == shell.exterior_count {
        closed
            .iter()
            .map(|outer| {
                let id = w.entity(format!(
                    "MANIFOLD_SOLID_BREP('SolidCraft boundary',#{outer})"
                ));
                format!("#{id}")
            })
            .collect::<Vec<_>>()
            .join(",")
    } else {
        let voids = closed[1..]
            .iter()
            .map(|c| {
                let id = w.entity(format!("ORIENTED_CLOSED_SHELL('',*,#{c},.F.)"));
                format!("#{id}")
            })
            .collect::<Vec<_>>()
            .join(",");
        let id = w.entity(format!(
            "BREP_WITH_VOIDS('SolidCraft boundary',#{outer},({voids}))"
        ));
        format!("#{id}")
    };
    // The representation placement stays at world zero; only geometry is translated.
    let origin = w.entity(format!("CARTESIAN_POINT('',{})", coord([0.0; 3])));
    let z_axis = w.entity("DIRECTION('',(0.,0.,1.))".into());
    let x_axis = w.entity("DIRECTION('',(1.,0.,0.))".into());
    let placement = w.entity(format!(
        "AXIS2_PLACEMENT_3D('',#{origin},#{z_axis},#{x_axis})"
    ));
    let context_id = w.next;
    let units_id = context_id + 3;
    let uncertainty_id = units_id + 3;
    writeln!(w.data, "#{context_id} = ( GEOMETRIC_REPRESENTATION_CONTEXT(3) GLOBAL_UNCERTAINTY_ASSIGNED_CONTEXT((#{uncertainty_id})) GLOBAL_UNIT_ASSIGNED_CONTEXT((#{units_id},#{},#{})) REPRESENTATION_CONTEXT('Context #1','3D Context with UNIT and UNCERTAINTY') );", units_id+1,units_id+2).unwrap();
    writeln!(
        w.data,
        "#{units_id} = ( LENGTH_UNIT() NAMED_UNIT(*) SI_UNIT(.MILLI.,.METRE.) );"
    )
    .unwrap();
    writeln!(
        w.data,
        "#{} = ( NAMED_UNIT(*) PLANE_ANGLE_UNIT() SI_UNIT($,.RADIAN.) );",
        units_id + 1
    )
    .unwrap();
    writeln!(
        w.data,
        "#{} = ( NAMED_UNIT(*) SI_UNIT($,.STERADIAN.) SOLID_ANGLE_UNIT() );",
        units_id + 2
    )
    .unwrap();
    writeln!(w.data, "#{uncertainty_id} = UNCERTAINTY_MEASURE_WITH_UNIT(LENGTH_MEASURE(1.E-07),#{units_id},'distance_accuracy_value','confusion accuracy');").unwrap();
    let product_category = uncertainty_id + 1;
    writeln!(
        w.data,
        "#{product_category} = PRODUCT_RELATED_PRODUCT_CATEGORY('part',$,(#7));"
    )
    .unwrap();
    let header = "ISO-10303-21;\nHEADER;\nFILE_DESCRIPTION(('SolidCraft rational boundary'),'2;1');\nFILE_NAME('SolidCraft boundary','@UTC@',('SolidCraft'),('SolidCraft'),'SolidCraftTrivariate','SolidCraft','');\nFILE_SCHEMA(('AUTOMOTIVE_DESIGN { 1 0 10303 214 1 1 1 1 }'));\nENDSEC;\nDATA;\n#1 = APPLICATION_PROTOCOL_DEFINITION('international standard','automotive_design',2000,#2);\n#2 = APPLICATION_CONTEXT('core data for automotive mechanical design processes');\n#3 = SHAPE_DEFINITION_REPRESENTATION(#4,#10);\n#4 = PRODUCT_DEFINITION_SHAPE('','',#5);\n#5 = PRODUCT_DEFINITION('design','',#6,#9);\n#6 = PRODUCT_DEFINITION_FORMATION('','',#7);\n#7 = PRODUCT('SolidCraft rational boundary','SolidCraft rational boundary','',(#8));\n#8 = PRODUCT_CONTEXT('',#2,'mechanical');\n#9 = PRODUCT_DEFINITION_CONTEXT('part definition',#2,'design');\n";
    let mut output = header.replace("@UTC@", &exchange_timestamp()?);
    writeln!(
        output,
        "#10 = ADVANCED_BREP_SHAPE_REPRESENTATION('',(#{placement},{solids}),#{context_id});"
    )
    .unwrap();
    output.push_str(&w.data);
    output.push_str("ENDSEC;\nEND-ISO-10303-21;\n");
    Ok(output)
}

/// Sew the exact exterior span faces using their original chart-side provenance.
pub(crate) fn export_span_boundary(
    cells: Vec<crate::bracket::BracketBlock>,
    parent: &Json,
    recognize_cylinders: bool,
) -> Result<String, &'static str> {
    export_span_boundary_in_frame(cells, parent, recognize_cylinders, 0)
}

pub(crate) fn export_span_boundary_in_frame(
    cells: Vec<crate::bracket::BracketBlock>,
    parent: &Json,
    recognize_cylinders: bool,
    origin_z_mm: i64,
) -> Result<String, &'static str> {
    use crate::json::object;
    let design = parent.field("design_faces")?.items()?;
    let mut faces = Vec::new();
    for face in crate::incidence::enumerate_faces(&cells)?.exterior {
        let side = format!("{}{}", ["u", "v", "w"][face.axis], u8::from(face.upper));
        let (owner, _) = face.block.rsplit_once('#').ok_or("missing chart ID")?;
        let feature = design
            .iter()
            .find(|f| {
                f.field("block").and_then(Json::text) == Ok(owner)
                    && f.field("side").and_then(Json::text) == Ok(side.as_str())
            })
            .ok_or("missing parent design face")?
            .field("feature")?
            .clone();
        faces.push(object([
            ("block", Json::String(face.block)),
            ("side", Json::String(side)),
            ("feature", feature),
        ]));
    }
    let shell_input = object([
        ("blocks", crate::bracket_json::encode_blocks(cells)),
        ("design_faces", Json::Array(faces)),
    ]);
    let shell =
        crate::boundary_shell::shell_from_faces(&shell_input, &Json::Null, "fixed_partition_rims")?;
    write_shell_in_frame(shell, recognize_cylinders, origin_z_mm)
}
