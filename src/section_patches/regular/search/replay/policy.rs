//! The policy contains *only* automatic choices. Versioned by the feature
//! context, content-addressed with the definition and the single native body.
mod arrangement;
use super::*;
use crate::{
    json::object,
    nurbs_body::codec::{array, number, parse_ratio, ratio, text, tuple},
    nurbs_volume::{rational, stored_ratio},
};
use chart::Factorization;

type Checked<T> = Result<T, &'static str>;
pub(crate) const CONTEXT: &str = "polygonal-section:locked-charts-v1";
const BAD: &str = "invalid locked section policy";
const LIMIT: &str = "locked section policy budget";
// Resource limits for this optional reader, not geometric tolerances.
// Bound pairwise incidence work and aggregate tensor products independently.
const MAX_EDGES: usize = 256;
const MAX_SPANS: usize = crate::exact::spline::MAX_CONTROLS;

fn bounded(j: &Json) -> Checked<&[Json]> {
    let v = j.items()?;
    if v.len() > MAX_EDGES {
        return Err(LIMIT);
    }
    Ok(v)
}

// Bound the parsed policy and definition before serialization, big-number
// parsing, perimeter reconstruction or chart work. This also covers callers
// constructing Json trees directly, outside the depth-limited JSON reader.
fn preflight(value: &Json, depth: usize, remaining: &mut usize) -> Checked<()> {
    *remaining = remaining.checked_sub(1).ok_or(LIMIT)?;
    if depth > 12 {
        return Err(LIMIT);
    }
    match value {
        Json::Object(map) if map.len() <= MAX_EDGES => {
            for (key, v) in map {
                if key.len() > 128 {
                    return Err(LIMIT);
                }
                preflight(v, depth + 1, remaining)?;
            }
        }
        Json::Array(values) if values.len() <= MAX_EDGES => {
            for v in values {
                preflight(v, depth + 1, remaining)?;
            }
        }
        Json::String(s) if s.len() <= 256 => (),
        Json::Number(s) if s.len() <= 64 => (),
        _ => return Err(LIMIT),
    }
    Ok(())
}

pub(crate) fn check_design(j: &Json) -> Checked<()> {
    preflight(j, 0, &mut { MAX_SPANS })?;
    let mut left = MAX_EDGES;
    let mut names = BTreeSet::new();
    for c in std::iter::once(j.field("outer")?).chain(bounded(j.field("operations")?)?) {
        if !names.insert(c.field("id")?.text()?) {
            return Err(BAD);
        }
        let n = if let Ok(entities) = c.field("nurbs_entities") {
            if c.field("vertices").is_ok() || c.field("entity_ids").is_ok() {
                return Err(BAD);
            }
            // Charge the source net rather than counting a closed curve
            // as a single edge. The audited reader validates knots and seams.
            bounded(entities)?.iter().try_fold(0usize, |sum, e| {
                sum.checked_add(bounded(e.field("controls")?)?.len())
                    .ok_or(LIMIT)
            })?
        } else {
            let n = bounded(c.field("vertices")?)?.len();
            if bounded(c.field("entity_ids")?)?.len() != n {
                return Err(BAD);
            }
            n
        };
        left = left.checked_sub(n).ok_or(LIMIT)?;
    }
    Ok(())
}

fn exact(q: &Q) -> Checked<Json> {
    Ok(ratio(stored_ratio(q.clone()).map_err(|_| LIMIT)?))
}
fn read_q(j: &Json) -> Checked<Q> {
    let v = parse_ratio(j)?;
    if ratio(v) != *j {
        return Err(BAD);
    }
    Ok(rational(v))
}
fn coords(p: &P) -> Checked<Json> {
    Ok(Json::Array(vec![exact(&p[0])?, exact(&p[1])?]))
}
fn point(j: &Json) -> Checked<P> {
    tuple(j, read_q)
}
fn factor(j: &Json) -> Checked<usize> {
    let n = j.number()?;
    if !quality::valid_factor(n) {
        return Err(BAD);
    }
    Ok(n)
}
fn axis(j: &Json) -> Checked<Vec<usize>> {
    let v = bounded(j)?;
    if v.is_empty() {
        return Err(BAD);
    }
    v.iter().map(factor).collect()
}
fn factors(j: &Json, axial: usize) -> Checked<Vec<quality::ParentGrid>> {
    let mut fuel = MAX_SPANS;
    let mut ids = BTreeSet::new();
    let mut grids = vec![];
    for p in bounded(j)? {
        p.keys(&["parent", "u", "v"])?;
        if !ids.insert(p.field("parent")?.text()?) {
            return Err(BAD);
        }
        let g = quality::ParentGrid {
            u: axis(p.field("u")?)?,
            v: axis(p.field("v")?)?,
        };
        // Bounded vector lengths and dyadic factors precede each product.
        fuel = fuel.checked_sub(g.spans(axial)).ok_or(LIMIT)?;
        grids.push(g);
    }
    if grids.is_empty() {
        return Err(BAD);
    }
    Ok(grids)
}
fn chart(j: &Json) -> Checked<Factorization> {
    match j {
        Json::String(s) if s == "fan" => Ok(Factorization::Fan),
        Json::String(s) if s == "smooth" => Ok(Factorization::Smooth),
        Json::Array(_) => Ok(Factorization::Quad(tuple(j, Json::number)?)),
        _ => Err(BAD),
    }
}

// A new variant must not compile until it has a wire spelling. Derive
// the inverse from the same match arms and reject duplicate spellings.
macro_rules! policy_labels {
    ($kind:ident { $($variant:ident => $name:literal),+ $(,)? }) => {
        #[deny(unreachable_patterns)]
        impl $kind {
            fn policy_label(self) -> Json {
                text(match self { $(Self::$variant => $name,)+ })
            }
            fn from_policy_label(value: &Json) -> Checked<Self> {
                match value.text()? {
                    $($name => Ok(Self::$variant),)+
                    _ => Err(BAD),
                }
            }
        }
    };
}

policy_labels!(Proposal {
    Original => "rays",
    Chord => "chord",
    Slide => "slide",
    Bridge => "bridge",
    Host => "host",
    Extension => "extension",
});
policy_labels!(Level { A => "A", B => "B", C => "C" });

fn identity(design: &Json) -> Json {
    text(crate::digest::sha256_hex(design.to_string().as_bytes()))
}

impl Realization {
    pub(crate) fn policy(&self, design: &Json, body: &NurbsBody) -> Checked<Json> {
        if self.grids.len() != body.parents.len() {
            return Err(BAD);
        }
        let parents = array(self.grids.iter().zip(&body.parents), |(g, p)| {
            object([
                ("parent", text(&p.id)),
                ("u", array(&g.u, number)),
                ("v", array(&g.v, number)),
            ])
        });
        let cuts = self
            .layout
            .cuts
            .iter()
            .map(|c| Ok(Json::Array(vec![coords(&c.from)?, coords(&c.to)?])))
            .collect::<Checked<_>>()?;
        let charts = self
            .charts
            .iter()
            .map(|f| match f {
                Factorization::Fan => Ok(text("fan")),
                Factorization::Quad(indices) => Ok(array(indices, number)),
                Factorization::Smooth => Ok(text("smooth")),
            })
            .collect::<Checked<_>>()?;
        Ok(object([
            ("context", text(CONTEXT)),
            ("definition", identity(design)),
            ("source", self.source.policy_label()),
            ("grade", self.level.policy_label()),
            ("anchor", text(&self.sketch.outer.spans[0].entity_id)),
            ("walls", arrangement::walls(self)?),
            ("cuts", Json::Array(cuts)),
            (
                "designated",
                Json::Array(
                    self.layout
                        .designated
                        .iter()
                        .map(coords)
                        .collect::<Checked<_>>()?,
                ),
            ),
            ("charts", Json::Array(charts)),
            ("parents", parents),
            ("axial", number(self.axial)),
        ]))
    }

    pub(crate) fn load(design: &Json, record: &Json) -> Checked<Self> {
        preflight(record, 0, &mut { MAX_SPANS })?;
        record.keys(&[
            "context",
            "definition",
            "source",
            "grade",
            "anchor",
            "walls",
            "cuts",
            "designated",
            "charts",
            "parents",
            "axial",
        ])?;
        check_design(design)?;
        if record.field("context")?.text()? != CONTEXT
            || record.field("definition")? != &identity(design)
        {
            return Err(BAD);
        }
        let source = Proposal::from_policy_label(record.field("source")?)?;
        let level = Level::from_policy_label(record.field("grade")?)?;
        let axial = factor(record.field("axial")?)?;
        let grids = factors(record.field("parents")?, axial)?;
        let charts = bounded(record.field("charts")?)?
            .iter()
            .map(chart)
            .collect::<Checked<Vec<_>>>()?;
        if charts.is_empty() || charts.len() > grids.len() {
            return Err(BAD);
        }
        let world = curved_skeleton::separated_section(design)?;
        let (sketch, _) = frame::for_search(&world)?;
        if record.field("anchor")?.text()? != sketch.outer.spans[0].entity_id {
            return Err(BAD);
        }
        let layout = arrangement::decode(&sketch, record)?;
        Ok(Self {
            sketch,
            layout,
            source,
            level,
            grids,
            axial,
            charts,
        })
    }
}
