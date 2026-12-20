//! Offline readback, not a persistent body or exchange schema. Input is a
//! base sketch_layers_v2 recipe with integral heights, not a feature history.
//! Default is through-only. --blind requires one partial-depth cut from above.
mod recipe_input;
use recipe_input::{curve, vecq};
use solidcraft_trivariate::{
    analysis_annulus::{self, Element, Request},
    analysis_pocket,
    analysis_rails::Entity,
    exact::bezier::Q,
    json::{self, Json},
    nurbs_cross::NurbsCurve2,
};
use std::io::Read;
fn q(n: i64) -> Q {
    Q::from_integer(n.into())
}
fn read(value: &Json) -> Result<Vec<NurbsCurve2>, &'static str> {
    value
        .field("nurbs_entities")?
        .items()?
        .iter()
        .map(curve)
        .collect()
}
fn entities<'a>(
    input: &'a Json,
    curves: &'a [NurbsCurve2],
) -> Result<Vec<Entity<'a>>, &'static str> {
    curves
        .iter()
        .zip(input.field("nurbs_entities")?.items()?)
        .map(|(curve, r)| {
            Ok(Entity {
                id: r.field("id")?.text()?,
                curve,
                events: &[],
            })
        })
        .collect()
}
fn main() -> Result<(), Box<dyn std::error::Error>> {
    let mut s = String::new();
    std::io::stdin().read_to_string(&mut s)?;
    let input = json::parse(&s)?;
    input.keys(&[
        "family",
        "base_operation_id",
        "operations",
        "outer",
        "height_mm",
    ])?;
    if input.field("family")?.text()? != "sketch_layers_v2" {
        return Err("unsupported input".into());
    }
    let [cut] = input.field("operations")?.items()? else {
        return Err("expected one operation".into());
    };
    let stock = input.field("outer")?;
    stock.keys(&["id", "nurbs_entities"])?;
    cut.keys(&[
        "id",
        "nurbs_entities",
        "operation",
        "operation_id",
        "z_interval_mm",
    ])?;
    let [lo, hi] = cut.field("z_interval_mm")?.items()? else {
        return Err("invalid removal interval".into());
    };
    let blind = match std::env::args().skip(1).collect::<Vec<_>>().as_slice() {
        [] => false,
        [arg] if arg == "--blind" => true,
        _ => return Err("expected no argument or --blind".into()),
    };
    let floor = lo.number::<i64>()?;
    let height = input.field("height_mm")?.number::<i64>()?;
    if cut.field("operation")?.text()? != "remove"
        || (!blind && floor != 0)
        || hi.number::<i64>()? != height
    {
        return Err("unsupported removal interval".into());
    }
    let a = read(stock)?;
    let b = read(cut)?;
    let request = Request {
        stock: input.field("base_operation_id")?.text()?,
        removal: cut.field("operation_id")?.text()?,
        outer: &entities(stock, &a)?,
        inner: &entities(cut, &b)?,
        height: q(height),
        layers: 4,
        radial_break: q(1) / q(4),
        max_elements: 256,
        max_kappa: q(50),
        speed_ratio: q(4),
        chart_budget: 32,
    };
    if blind {
        let mesh = analysis_pocket::plan(&request, &q(floor))?;
        annular(&mesh.annulus);
        for (r, group) in [(2, &mesh.disk.collar), (3, &mesh.disk.core)] {
            for (i, column) in group.iter().enumerate() {
                for (j, e) in column.iter().enumerate() {
                    emit(
                        e,
                        [r, i, j],
                        &mesh.annulus,
                        vec![
                            ("floor", txt(&mesh.floor.to_string())),
                            ("phase", Json::Number(mesh.disk.phase.to_string())),
                            ("inset", txt(&mesh.disk.inset.to_string())),
                        ],
                    );
                }
            }
        }
    } else {
        annular(&analysis_annulus::plan(&request)?);
    }
    Ok(())
}

fn txt(s: &str) -> Json {
    Json::String(s.to_owned())
}
fn emit(e: &Element, cell: [usize; 3], mesh: &analysis_annulus::Mesh, extra: Vec<(&str, Json)>) {
    let triple = |v: [usize; 3]| Json::Array(v.map(|n| Json::Number(n.to_string())).into());
    let mut fields = vec![
        ("cell", triple(cell)),
        ("degree", triple(e.degree)),
        (
            "controls",
            Json::Array(e.net.iter().map(|h| vecq(h)).collect()),
        ),
        ("stock", txt(&mesh.stock.operation)),
        ("removal", txt(&mesh.hole.operation)),
        ("det_lower", txt(&e.proof.det_lower.to_string())),
        (
            "kappa_squared_upper",
            txt(&e.proof.kappa2_squared_upper.to_string()),
        ),
        ("leaves", Json::Number(e.proof.leaves.to_string())),
    ];
    fields.extend(extra);
    println!(
        "{}",
        Json::Object(fields.into_iter().map(|(k, v)| (k.to_owned(), v)).collect())
    );
}

fn annular(mesh: &analysis_annulus::Mesh) {
    for (i, s) in mesh.sectors.iter().enumerate() {
        let rail = &mesh.hole.rails[s.rail];
        let chart = &rail.charts[s.chart];
        for (r, ring) in s.elements.iter().enumerate() {
            for (j, e) in ring.iter().enumerate() {
                emit(
                    e,
                    [r, i, j],
                    mesh,
                    vec![
                        ("outer", txt(&mesh.stock.rails[s.outer_rail].entity)),
                        ("inner", txt(&rail.entity)),
                        ("outer_interval", vecq(&s.outer_interval)),
                        ("inner_chart", vecq(&chart.source)),
                        ("lambda", txt(&chart.lambda.to_string())),
                        ("inner_interval", vecq(&s.interval)),
                    ],
                );
            }
        }
    }
}
