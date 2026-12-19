//! Offline readback of an existing recipe contour. Not a new body/job format.
use solidcraft_trivariate::{
    analysis_rails::{self, Entity},
    exact::bezier::Q,
    json::{self, object, Json},
    nurbs_cross::NurbsCurve2,
};
use std::io::Read;
fn vecq(v: &[Q]) -> Json {
    Json::Array(v.iter().map(|x| Json::String(x.to_string())).collect())
}
fn curve(row: &Json) -> Result<NurbsCurve2, &'static str> {
    row.keys(&["id", "degree", "knots", "controls"])?;
    let mut controls = Vec::new();
    for h in row.field("controls")?.items()? {
        let [x, y, w] = h.items()? else {
            return Err("expected xyw");
        };
        controls.push([x.number()?, y.number()?, w.number()?]);
    }
    Ok(NurbsCurve2 {
        degree: row.field("degree")?.number()?,
        knots: row
            .field("knots")?
            .items()?
            .iter()
            .map(Json::number)
            .collect::<Result<_, _>>()?,
        controls,
    })
}
fn main() -> Result<(), Box<dyn std::error::Error>> {
    let mut s = String::new();
    std::io::stdin().read_to_string(&mut s)?;
    let input = json::parse(&s)?;
    let id = input
        .field("operation_id")
        .or_else(|_| input.field("id"))?
        .text()?;
    let rows = input.field("nurbs_entities")?.items()?;
    let curves = rows.iter().map(curve).collect::<Result<Vec<_>, _>>()?;
    let entities = curves
        .iter()
        .zip(rows)
        .map(|(curve, r)| {
            Ok(Entity {
                id: r.field("id")?.text()?,
                curve,
                events: &[],
            })
        })
        .collect::<Result<Vec<_>, &'static str>>()?;
    let result = analysis_rails::plan(id, &entities, &Q::from_integer(4.into()), 32)?;
    for r in result.rails {
        for c in r.charts {
            println!(
                "{}",
                object([
                    ("operation", Json::String(result.operation.clone())),
                    ("entity", Json::String(r.entity.clone())),
                    ("start", Json::String(format!("{:?}", c.start))),
                    ("corner", Json::Bool(c.corner)),
                    ("source", vecq(&c.source)),
                    ("lambda", Json::String(c.lambda.to_string())),
                    ("time", vecq(&c.time)),
                    ("speed2", vecq(&r.speed2)),
                    ("local_speed2", vecq(&c.local_speed2)),
                    (
                        "controls",
                        Json::Array(c.controls.iter().map(|h| vecq(h)).collect())
                    )
                ])
            );
        }
    }
    Ok(())
}
