//! Independent of the desktop and of its inverse when a parent address is given.
//! Same native parent solver as FieldCraft. Input lines are x y z in mm or
//! parent u v w. A missing value stays missing so that a seam cannot be masked.
use column_elasticity::parents::{solve_graded, Geometry, Load, Study};
use solidcraft_trivariate::{json::parse, nurbs_body::WideNurbsBody};
use std::collections::BTreeSet;
use std::io::{self, BufRead};

type Error = Box<dyn std::error::Error>;

fn select(src: &str) -> Result<BTreeSet<usize>, Error> {
    Ok(src.split(',').map(str::parse).collect::<Result<_, _>>()?)
}

// Read parent, axis, numerator and denominator. Elevate to the field
// degree before adding a simple knot. Otherwise a linear geometric line
// elevated afterwards would impose a triple knot, changing regularity.
fn insert_knots(body: &mut WideNurbsBody, dest: &str) -> Result<(), Error> {
    use solidcraft_trivariate::constraint_system::Ratio;
    use std::io::Write;
    for line in io::stdin().lock().lines() {
        let line = line?;
        let row: Vec<_> = line.split_whitespace().collect();
        let [id, axis, n, d] = row.as_slice() else {
            return Err("expected parent axis numerator denominator".into());
        };
        let axis = axis.parse::<usize>()?;
        let cell = body
            .parents
            .get_mut(id.parse::<usize>()?)
            .ok_or("unknown parent")?;
        let q = Ratio::new(n.parse()?, d.parse()?)?;
        let degree = *cell.degrees.get(axis).ok_or("unknown axis")?;
        *cell = cell
            .elevate_degree(axis, degree.max(3))
            .map_err(|e| format!("elevation: {e:?}"))?
            .insert_knot(axis, q, 1)
            .map_err(|e| format!("insertion: {e:?}"))?;
    }
    body.validate_structure()?;
    body.validate_interface_orientation()?;
    std::fs::File::create_new(dest)?.write_all(body.to_json().to_string().as_bytes())?;
    Ok(())
}

fn main() -> Result<(), Error> {
    let a: Vec<_> = std::env::args().skip(1).collect();
    if a.len() == 3 && a[0] == "--insert" {
        let mut body = WideNurbsBody::from_json(&parse(&std::fs::read_to_string(&a[1])?)?)?;
        return insert_knots(&mut body, &a[2]);
    }
    if a.len() != 10 {
        return Err("BODY FIXED LOADED PRESSURE E NU SPACING MODE ORDER REACH required".into());
    }
    let body = WideNurbsBody::from_json(&parse(&std::fs::read_to_string(&a[0])?)?)?;
    let (depth, shoulders) = match a[7].as_str() {
        "native_uniform" => (0, false),
        "native_clamps" => (3, false),
        "native_edges" => (3, true),
        _ => return Err("unexpected analysis grading".into()),
    };
    let p = Study {
        fixed: vec![select(&a[1])?],
        loads: vec![(select(&a[2])?, Load::Pressure(a[3].parse()?))],
        body_force: [0.; 3],
        young: a[4].parse()?,
        poisson: a[5].parse()?,
        spacing: a[6].parse()?,
        depth,
        order: a[8].parse()?,
    };
    let reach: f64 = a[9].parse()?;
    let g = Geometry::new(&body, p.order)?;
    let f = solve_graded(&body, &p, &[[Some(0.); 3]], shoulders)?;
    println!(
        r#"{{"parents":{},"spans":{},"free":{},"volume":{},"energy":{},"force":{:?},"reaction":{:?},"residual":{},"knots":{:?},"degrees":{:?}}}"#,
        f.parents,
        f.spans,
        f.free,
        f.volume,
        f.energy,
        f.applied,
        f.reaction,
        f.residual,
        f.knots(),
        f.degrees()
    );
    for line in io::stdin().lock().lines() {
        let line = line?;
        let row: Vec<_> = line.split_whitespace().collect();
        let loc = match row.as_slice() {
            [x, y, z] => g.locate([x.parse()?, y.parse()?, z.parse()?], reach),
            [id, u, v, w] => Some((id.parse()?, [u.parse()?, v.parse()?, w.parse()?])),
            _ => return Err("expected x y z or parent u v w".into()),
        };
        let Some((id, u)) = loc else {
            println!("null");
            continue;
        };
        if id >= body.parents.len() || u.iter().any(|x| !(0.0..=1.0).contains(x)) {
            return Err("parent address out of range".into());
        }
        let s = f.sample(id, u)?;
        let t = s.stress;
        let stress = [t[0][0], t[1][1], t[2][2], t[0][1], t[0][2], t[1][2]];
        println!(
            r#"{{"parent":{},"uvw":{:?},"at":{:?},"displacement":{:?},"stress":{:?}}}"#,
            id, u, s.position, s.displacement, stress
        );
    }
    Ok(())
}
