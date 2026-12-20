use solidcraft_trivariate::{exact::bezier::Q, json::Json, nurbs_cross::NurbsCurve2};
pub fn vecq(v: &[Q]) -> Json {
    Json::Array(v.iter().map(|x| Json::String(x.to_string())).collect())
}
pub fn curve(row: &Json) -> Result<NurbsCurve2, &'static str> {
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
