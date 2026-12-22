//! Predict every exterior piece from material adjacency, not from its name
//! or from the result of trace matching. Never expose a separator as a wall.
use super::*;

#[derive(Clone, Debug, PartialEq, Eq, PartialOrd, Ord)]
pub enum Source {
    Stock {
        axis: usize,
        upper: bool,
    },
    Wall {
        profile: String,
        upper: bool,
    },
    Floor {
        profile: String,
    },
    /// At the common x ends, a piece can straddle the swept strips. Give
    /// the ordered union rather than guessing a single tool at a sample.
    End {
        upper: bool,
        profiles: Vec<String>,
    },
}
impl Design {
    pub(super) fn label(
        &self,
        out: &mut BTreeMap<BlockSide, Source>,
        id: &str,
        wing: Option<bool>,
        slab: Slab,
        band: usize,
    ) {
        let mut bind = |axis, upper, source| {
            out.insert(
                BlockSide {
                    block: id.into(),
                    axis,
                    upper,
                },
                source,
            );
        };
        let stock = |axis, upper| Source::Stock { axis, upper };
        let a = &self.a.owner;
        let b = &self.b.owner;
        if band == 0 {
            bind(2, false, stock(1, false));
        }
        if band == 4 {
            bind(2, true, stock(1, true));
        }
        if slab == Approach {
            bind(1, false, stock(2, true));
        }
        if slab == Stock {
            bind(1, true, stock(2, false));
        }
        if let Some(upper) = wing {
            bind(0, upper, stock(0, upper));
            if !slab.bands(false).contains(&band) {
                let mut profiles = vec![a.clone()];
                if slab != Deep {
                    profiles.push(b.clone());
                }
                bind(0, !upper, Source::End { upper, profiles });
            }
            return;
        }
        let wall = |p: &String, upper| Source::Wall {
            profile: p.clone(),
            upper,
        };
        match (slab, band) {
            (Approach, 0) => bind(2, true, wall(a, false)),
            (Approach, 4) => bind(2, false, wall(b, true)),
            (Reversed, 0) => bind(2, true, wall(b, false)),
            (Reversed | Deep, 4) => bind(2, false, wall(a, true)),
            (Deep, 1) => {
                bind(2, true, wall(a, false));
                bind(1, false, Source::Floor { profile: b.clone() });
            }
            (Stock, 2 | 3) => bind(1, false, Source::Floor { profile: a.clone() }),
            _ => {}
        }
    }
}
