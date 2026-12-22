//! Shared certified straight-sweep plan. Temporary columns, not persistent
//! identities. The geometry policy never consults a solver job.
use crate::{
    analysis_annulus::{self as ring, q, xy, Element, Request},
    analysis_pocket::{self as pocket, Disk},
    analysis_rails::{self as rails, Cycle, Entity},
    curved_skeleton::decimal,
    exact::{
        bezier::Q,
        sweep::{self, Result},
    },
    json::Json,
    nurbs_cross::NurbsCurve2,
};
use num_traits::Zero;

/// Source knots, not the clock of the disposable subdivision.
#[derive(Clone, Debug)]
pub struct Trace {
    pub operation: String,
    pub entity: String,
    pub interval: [Q; 2],
    /// Original parameter interpolates the endpoints at L*t/(1-t+L*t).
    pub clock_ratio: Q,
}
#[derive(Debug)]
pub struct Column {
    pub elements: Vec<Element>,
    /// Side u=0 (opening) or u=1 (stock); `first` is the first exposed layer.
    pub wall: Option<(usize, usize, Trace)>,
}
#[derive(Debug)]
pub struct View {
    pub columns: Vec<Column>,
    pub stock: String,
    pub opening: Option<String>,
    pub layers: usize,
    pub floor_layer: Option<usize>,
}

pub(crate) fn trace(c: &Cycle, r: usize, i: usize, interval: [Q; 2]) -> Trace {
    let rail = &c.rails[r];
    let chart = &rail.charts[i];
    let [a, b] = &chart.source;
    let denominator = |s: &Q| q(1) - s + &chart.lambda * s;
    Trace {
        clock_ratio: denominator(&interval[1]) / denominator(&interval[0]),
        operation: c.operation.clone(),
        entity: rail.entity.clone(),
        interval: interval.map(|t| {
            let u = &chart.lambda * &t;
            a + (b - a) * &u / (q(1) - t + &u)
        }),
    }
}

pub(crate) fn append_disk(out: &mut View, d: Disk, wall: Vec<Trace>) {
    let mut traces = wall.into_iter();
    for elements in d.collar.into_iter().chain(d.core) {
        out.columns.push(Column {
            elements,
            wall: traces.next().map(|t| (1, 0, t)),
        });
    }
}

fn solid(req: &Request<'_>, view: &mut View, accept: ring::Accept) -> Result<()> {
    let c = rails::plan(req.stock, req.outer, &req.speed_ratio, req.chart_budget)?;
    let count: usize = c.rails.iter().map(|r| r.charts.len()).sum();
    let h = &req.height / q(req.layers);
    for k in 1..=4 {
        if count > req.max_elements / req.layers / 3 / k {
            break;
        }
        let arcs = ring::arcs(&c, 2 * k)?;
        if ring::fan(&arcs, &[]).is_err() {
            continue;
        }
        let wall = arcs
            .iter()
            .map(|a| {
                let [w, _] = sweep::common(&a.net, &xy(&a.net[0]), &xy(&a.net[a.net.len() - 1]))?;
                Ok(w)
            })
            .collect::<Result<Vec<_>>>()?;
        if let Ok(d) = pocket::fill(wall, &h, req.layers, &req.max_kappa, None) {
            if d.validate_columns(accept).is_err() {
                continue;
            }
            append_disk(
                view,
                d,
                arcs.into_iter()
                    .map(|a| trace(&c, a.rail, a.chart, a.interval))
                    .collect(),
            );
            return Ok(());
        }
    }
    Err("no certified solid disk within budget")
}

fn opening(req: &Request<'_>, view: &mut View, floor: &Q, accept: ring::Accept) -> Result<()> {
    let (a, d) = if floor.is_zero() {
        (
            ring::search(req, |_| true, |s| ring::check_columns(s, accept))?.0,
            None,
        )
    } else {
        let m = pocket::plan_at(req, floor, view.floor_layer.ok_or("missing floor")?, accept)?;
        (m.annulus, Some(m.disk))
    };
    for s in a.sectors {
        let [inner, outer] = s.elements;
        view.columns.push(Column {
            elements: inner,
            wall: Some((
                0,
                view.floor_layer.unwrap_or(0),
                trace(&a.hole, s.rail, s.chart, s.interval),
            )),
        });
        view.columns.push(Column {
            elements: outer,
            wall: Some((1, 0, trace(&a.stock, s.outer_rail, 0, s.outer_interval))),
        });
    }
    if let Some(disk) = d {
        append_disk(view, disk, vec![]);
    }
    Ok(())
}

struct Curve<'a>(&'a str, NurbsCurve2);
impl<'a> Curve<'a> {
    fn input(e: &'a Json) -> Result<Self> {
        e.keys(&["id", "degree", "knots", "controls"])?;
        let mut controls = vec![];
        for h in e.field("controls")?.items()? {
            let [x, y, w] = h.items()? else {
                return Err("expected xyw");
            };
            controls.push([x.number()?, y.number()?, w.number()?]);
        }
        Ok(Self(
            e.field("id")?.text()?,
            NurbsCurve2 {
                degree: e.field("degree")?.number()?,
                knots: e
                    .field("knots")?
                    .items()?
                    .iter()
                    .map(Json::number)
                    .collect::<Result<_>>()?,
                controls,
            },
        ))
    }
    fn entity(&self) -> Entity<'_> {
        Entity {
            id: self.0,
            curve: &self.1,
            events: &[],
        }
    }
}
fn curves(row: &Json, cut: bool) -> Result<Vec<Curve<'_>>> {
    if row.field("id")?.text()?.trim().is_empty() {
        return Err("empty contour id");
    }
    let mut fields = vec!["id"];
    if cut {
        fields.extend(["operation_id", "operation", "z_interval_mm"]);
    }
    if let Ok(n) = row.field("nurbs_entities") {
        fields.push("nurbs_entities");
        row.keys(&fields)?;
        return n.items()?.iter().map(Curve::input).collect();
    }
    fields.extend(["vertices", "entity_ids"]);
    row.keys(&fields)?;
    let ids = row.field("entity_ids")?.items()?;
    let mut p = vec![];
    for v in row.field("vertices")?.items()? {
        let [x, y] = v.items()? else {
            return Err("expected xy");
        };
        p.push([x.number()?, y.number()?, 1]);
    }
    if p.len() != ids.len() || p.len() < 3 {
        return Err("missing polygon edges");
    }
    ids.iter()
        .enumerate()
        .map(|(i, id)| {
            Ok(Curve(
                id.text()?,
                NurbsCurve2 {
                    degree: 1,
                    knots: vec![0, 0, 1, 1],
                    controls: vec![p[i], p[(i + 1) % p.len()]],
                },
            ))
        })
        .collect()
}

fn removal<'a>(
    cut: &'a Json,
    stock: &str,
    outline: &Json,
    height: &Q,
) -> Result<(Vec<Curve<'a>>, &'a str, Q)> {
    let op = cut.field("operation_id")?.text()?;
    let [lo, hi] = cut.field("z_interval_mm")?.items()? else {
        return Err("expected height interval");
    };
    if cut.field("operation")?.text()? != "remove"
        || &decimal(hi)? != height
        || stock == op
        || outline.field("id")? == cut.field("id")?
    {
        return Err("expected distinct top removal");
    }
    Ok((curves(cut, true)?, op, decimal(lo)?))
}

/// The stock is already compiled. Parse only the new operation, not a
/// second analysis partition or an independently subdivided outer curve.
pub(crate) fn cavity_input(recipe: &Json) -> Result<(Cycle, Q, Q)> {
    let [cut] = recipe.field("operations")?.items()? else {
        return Err("one removal required");
    };
    let h = decimal(recipe.field("height_mm")?)?;
    let (inner, op, floor) = removal(
        cut,
        recipe.field("base_operation_id")?.text()?,
        recipe.field("outer")?,
        &h,
    )?;
    if floor < Q::zero() || floor >= h {
        return Err("invalid cavity floor");
    }
    let entities: Vec<_> = inner.iter().map(Curve::entity).collect();
    Ok((rails::plan(op, &entities, &q(4), 32)?, floor, h))
}

/// Plan one sketch frame. Input is the complete, untreated exact-mm
/// sketch_layers_v2 recipe, not a cropped base from a later edit.
pub fn prepare(base: &Json, budget: usize) -> Result<View> {
    let v = plan(base, None)?;
    if v.columns.iter().map(|c| c.elements.len()).sum::<usize>() > budget {
        return Err("recipe cell budget");
    }
    Ok(v)
}

pub(crate) fn plan(base: &Json, native: Option<ring::Accept>) -> Result<View> {
    base.keys(&[
        "family",
        "base_operation_id",
        "height_mm",
        "operations",
        "outer",
    ])?;
    let height = decimal(base.field("height_mm")?)?;
    if base.field("family")?.text()? != "sketch_layers_v2" || height <= Q::zero() {
        return Err("expected positive sketch extrusion");
    }
    let stock = base.field("base_operation_id")?.text()?;
    let outline = base.field("outer")?;
    let outer = curves(outline, false)?;
    let (inner, op, floor) = match base.field("operations")?.items()? {
        [] => (vec![], None, Q::zero()),
        [cut] => {
            let (inner, op, floor) = removal(cut, stock, outline, &height)?;
            (inner, Some(op), floor)
        }
        _ => return Err("multiple edits require another template"),
    };
    if floor < Q::zero() || floor >= height {
        return Err("invalid floor");
    }
    // First uniform division containing the exact design station. Do not snap.
    let (layers, floor_layer) =
        if let Some(n) = (4..=16).find(|n| (q(*n) * &floor / &height).is_integer()) {
            (n, (1..n).find(|i| q(*i) * &height == &floor * q(n)))
        } else if native.is_some() {
            // Choose the closest *index*, never round the physical station.
            let n = 4;
            let i = (1..n).min_by_key(|i| (q(*i) * &height - q(n) * &floor).pow(2));
            (n, i)
        } else {
            return Err("axial budget");
        };
    let req = Request {
        stock,
        removal: op.unwrap_or_default(),
        outer: &outer.iter().map(Curve::entity).collect::<Vec<_>>(),
        inner: &inner.iter().map(Curve::entity).collect::<Vec<_>>(),
        height,
        layers,
        radial_break: q(1) / q(4),
        max_elements: 4096,
        max_kappa: q(crate::tolerance::SHARED_MAX_KAPPA),
        speed_ratio: q(crate::tolerance::SECTION_SPEED_RATIO),
        chart_budget: 32,
    };
    let mut v = View {
        stock: stock.to_owned(),
        opening: op.map(str::to_owned),
        columns: vec![],
        layers,
        floor_layer,
    };
    let accept = native.unwrap_or(|_| Ok(()));
    if op.is_none() {
        solid(&req, &mut v, accept)?;
    } else {
        opening(&req, &mut v, &floor, accept)?;
    }
    Ok(v)
}
