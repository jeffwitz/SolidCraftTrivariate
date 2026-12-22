//! Complete and strict input for the station branch of native_feature_v1.
//! No law inference and no conversion through binary floating point.
use super::*;
use crate::{
    curved_skeleton::decimal,
    json::{object, Json},
    nurbs_body::codec::{array, number, parse_ratio, ratio, text},
    nurbs_volume::rational,
    section_patches::regular_section,
};

pub(crate) const SCHEMA: &str = "station_solid_v1";
fn scalar(j: &Json) -> Result<Q> {
    Ok(match j {
        Json::Array(_) => rational(parse_ratio(j)?),
        _ => decimal(j)?,
    })
}
fn tuple<T, const N: usize>(j: &Json, parse: impl Fn(&Json) -> Result<T>) -> Result<[T; N]> {
    j.items()?
        .iter()
        .map(parse)
        .collect::<Result<Vec<_>>>()?
        .try_into()
        .map_err(|_| "station vector dimension".into())
}
fn point(j: &Json) -> Result<Point3> {
    tuple(j, scalar)
}
fn frame(j: &Json) -> Result<Frame> {
    if j == &Json::Null {
        return Ok(Frame::default());
    }
    j.keys(&["origin", "axes"])?;
    Ok(Frame {
        origin: point(j.field("origin")?)?,
        axes: tuple(j.field("axes")?, point)?,
    })
}
fn step(j: &Json) -> Result<Step> {
    match j.field("kind")?.text()? {
        "line" => {
            j.keys(&["kind", "length"])?;
            Ok(Step::Line(scalar(j.field("length")?)?))
        }
        "line_to" => {
            j.keys(&["kind", "end"])?;
            Ok(Step::LineTo(point(j.field("end")?)?))
        }
        "arc" => {
            j.keys(&["kind", "normal", "radius", "half_tan"])?;
            Ok(Step::Arc {
                normal: tuple(j.field("normal")?, scalar)?,
                radius: scalar(j.field("radius")?)?,
                half_tan: scalar(j.field("half_tan")?)?,
            })
        }
        _ => Err("unsupported station step".into()),
    }
}
fn level(j: &Json) -> Result<Level> {
    j.keys(&["height", "section", "shift"])?;
    Ok(Level {
        height: scalar(j.field("height")?)?,
        section: j.field("section")?.clone(),
        shift: j.field("shift")?.number()?,
    })
}
fn construct(f: &Frame, law: &Json) -> Result<Solid> {
    let section = || -> Result<_> { regular_section(law.field("section")?) };
    match law.field("kind")?.text()? {
        "extrusion" => {
            law.keys(&["kind", "section", "length"])?;
            build(&section()?, f, Law::Line(scalar(law.field("length")?)?))
        }
        "revolution" => {
            law.keys(&["kind", "section", "axis", "offset", "quarters"])?;
            build(
                &section()?,
                f,
                Law::Turn {
                    axis: law.field("axis")?.number()?,
                    offset: scalar(law.field("offset")?)?,
                    quarters: law.field("quarters")?.number()?,
                },
            )
        }
        "loft" => {
            law.keys(&["kind", "levels"])?;
            let levels = law
                .field("levels")?
                .items()?
                .iter()
                .map(level)
                .collect::<Result<Vec<_>>>()?;
            loft(f, &levels)
        }
        "sweep" => {
            law.keys(&["kind", "section", "steps", "closed"])?;
            let steps = law
                .field("steps")?
                .items()?
                .iter()
                .map(step)
                .collect::<Result<Vec<_>>>()?;
            sweep(&section()?, f, &steps, law.field("closed")?.bool()?)
        }
        "polyline" => {
            law.keys(&["kind", "section", "points", "radii"])?;
            let points = law
                .field("points")?
                .items()?
                .iter()
                .map(point)
                .collect::<Result<Vec<_>>>()?;
            let radii = law
                .field("radii")?
                .items()?
                .iter()
                .map(scalar)
                .collect::<Result<Vec<_>>>()?;
            sweep(&section()?, f, &filleted_path(f, &points, &radii)?, false)
        }
        _ => Err("unknown station law".into()),
    }
}

// A source rectangle can cover the entire clock or just one interval.
// Account for every piece exactly. Ratio's derived Ord is NOT numerical.
fn provenance(s: &mut Solid) -> Result<()> {
    let mut faces = vec![];
    for mut r in s.body.boundary_regions.drain(..) {
        if r.region.axis == 2 {
            r.feature = if r.region.upper { "end" } else { "start" }.into();
            faces.push(r);
            continue;
        }
        let [lo, hi] = r.region.domain[1];
        let first = s
            .segment_knots
            .binary_search_by(|v| v.cmp_value(&lo))
            .map_err(|_| "unknown station wall start")?;
        let last = s
            .segment_knots
            .binary_search_by(|v| v.cmp_value(&hi))
            .map_err(|_| "unknown station wall end")?;
        if first >= last {
            return Err("reversed station wall".into());
        }
        for i in first..last {
            let mut wall = r.clone();
            wall.region.domain[1] = [s.segment_knots[i], s.segment_knots[i + 1]];
            let source = match &r.lineage {
                Json::String(_) => r.lineage.clone(),
                l => Json::Array(vec![
                    l.field("operation_id")?.clone(),
                    l.field("sketch_entity_id")?.clone(),
                ]),
            };
            wall.feature = format!("wall/{i}/{source}");
            wall.lineage = object([
                ("role", text("lateral")),
                ("segment", number(i)),
                ("source", r.lineage.clone()),
            ]);
            faces.push(wall);
        }
    }
    s.body.boundary_regions = faces;
    s.body.validate_structure()?;
    Ok(())
}

const RETAINED: &str = "retained_axial_spans";

pub(crate) fn compile(j: &Json) -> Result<(NurbsBody, Json)> {
    let (solid, _) = plan(j, None)?;
    finish(solid)
}

/// Only the editor gets a count from an already verified revision. Persist
/// an override iff automatic construction would not reproduce that grid.
pub(crate) fn edit_line(j: &mut Json, old_count: usize) -> Result<(NurbsBody, Json)> {
    let (solid, pinned) = plan(j, Some(old_count))?;
    let result = finish(solid)?;
    let Json::Object(fields) = j else {
        return Err("expected a station design".into());
    };
    if pinned {
        fields.insert(RETAINED.into(), number(old_count));
    } else {
        fields.remove(RETAINED);
    }
    Ok(result)
}

fn plan(j: &Json, previous: Option<usize>) -> Result<(Solid, bool)> {
    let requested = match j.field(RETAINED) {
        Ok(value) => {
            j.keys(&["schema", "frame", "law", RETAINED])?;
            Some(value.number::<usize>()?)
        }
        Err(_) => {
            j.keys(&["schema", "frame", "law"])?;
            None
        }
    };
    if j.field("schema")?.text()? != SCHEMA {
        return Err("unknown station schema".into());
    }
    let f = frame(j.field("frame")?)?;
    let law = j.field("law")?;
    let Some(count) = previous.or(requested) else {
        return Ok((construct(&f, law)?, false));
    };
    if requested.is_some_and(|n| n != count) || law.field("kind")?.text()? != "extrusion" {
        return Err("station edit cannot replace the axial grid or law".into());
    }
    law.keys(&["kind", "section", "length"])?;
    let (s, pinned) = store::retained_line(
        &regular_section(law.field("section")?)?,
        &f,
        scalar(law.field("length")?)?,
        count,
    )?;
    if previous.is_none() && !pinned {
        return Err("redundant station grid policy".into());
    }
    Ok((s, pinned))
}

fn finish(mut s: Solid) -> Result<(NurbsBody, Json)> {
    provenance(&mut s)?;
    let record = object([
        ("geometry", text("single_coverage")),
        ("map", text("positive_closed_spans")),
        (
            "condition",
            text(if s.within_limit() {
                "certified"
            } else {
                "indeterminate"
            }),
        ),
        ("limit", number(SHARED_MAX_KAPPA)),
        ("analysis", text(s.analysis())),
        ("matrix_error_mm", text(s.matrix_error_mm.to_string())),
        (
            "method",
            text(if s.matrix_error_mm.is_zero() {
                "exact"
            } else {
                "common_matrix_bernstein_box"
            }),
        ),
        ("domain", text("whole_section_and_all_segments")),
        ("segment_knots", array(s.segment_knots, ratio)),
    ]);
    Ok((s.body, record))
}
