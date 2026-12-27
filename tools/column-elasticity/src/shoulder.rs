//! Analysis-only knot insertion at a loaded cap meeting a taller neighbour.
use super::*;
use traces::{Segment, Traces};

#[derive(Clone, Copy, Debug, Default)]
pub enum Mode<'a> {
    Local(&'a edge_targets::Targets),
    #[default]
    Uniform,
    Planar,
    Height,
    Both,
}

#[derive(Default)]
pub struct Shoulder {
    pub roots: BTreeSet<usize>,
    pub ends: BTreeSet<usize>,
    pub levels: BTreeSet<Q>,
    pub corners: BTreeSet<usize>,
    pub local: bool,
}

impl Shoulder {
    pub fn mark(&mut self, s: &Segment) {
        self.roots.insert(s.root);
        self.ends.extend([s.ids[0], s.ids[3]]);
    }
    fn grid(&self, n: usize, ends: [bool; 2]) -> Knots {
        let mut g = Knots::new(n, ends);
        if self.local {
            g.depth = 3
        }
        g
    }
    pub fn classify(
        cells: &[Cell],
        tr: &Traces,
        faces: Option<&faces::Faces>,
        mode: Mode,
    ) -> Result<Self> {
        if let Mode::Local(targets) = mode {
            return targets.classify(cells, tr);
        }
        if matches!(mode, Mode::Uniform) {
            return Ok(Self::default());
        }
        let faces = faces.ok_or("grading requires a pressure group")?;
        let mut loaded = BTreeSet::new();
        let mut taller = BTreeSet::new();
        let z = &cells
            .iter()
            .find(|c| faces.loaded.contains(&c.parent))
            .ok_or("missing loaded level")?
            .z[1];
        // Trace roots, not coincident wall samples, establish incidence.
        for (c, sides) in cells.iter().zip(tr.edges.chunks_exact(4)) {
            let roots = sides.iter().flatten().map(|s| s.root);
            if faces.loaded.contains(&c.parent) {
                loaded.extend(roots);
            } else if c.z[0] < *z && *z < c.z[1] {
                taller.extend(roots);
            }
        }
        loaded.retain(|r| taller.contains(r));
        if loaded.is_empty() {
            return Err("no loaded cap against a taller column".into());
        }
        let mut out = Self::default();
        if matches!(mode, Mode::Planar | Mode::Both) {
            out.roots = loaded;
            for seg in tr
                .edges
                .iter()
                .flatten()
                .filter(|s| out.roots.contains(&s.root))
            {
                out.ends.extend([seg.ids[0], seg.ids[3]]);
            }
        }
        if matches!(mode, Mode::Height | Mode::Both) {
            out.levels.insert(z.clone());
        }
        Ok(out)
    }
    pub fn planar(&self, sides: &[Vec<Segment>], n: [usize; 2]) -> [Knots; 2] {
        [0, 1].map(|d| {
            self.grid(
                n[d],
                [0, 1].map(|e| {
                    sides[2 * d + e].iter().any(|s| {
                        self.roots.contains(&s.root)
                            || self.corners.contains(&s.ids[0])
                            || self.corners.contains(&s.ids[3])
                    })
                }),
            )
        })
    }
    pub fn trace(&self, s: &Segment, n: usize) -> Knots {
        self.grid(
            n,
            [0, 3].map(|i| {
                self.corners.contains(&s.ids[i])
                    || (!self.roots.contains(&s.root) && self.ends.contains(&s.ids[i]))
            }),
        )
    }
    pub fn height(&self, pair: &[Q], n: usize) -> Knots {
        self.grid(n, [0, 1].map(|i| self.levels.contains(&pair[i])))
    }
}

#[derive(Clone, Copy, Debug)]
pub struct Knots {
    base: usize,
    ends: [bool; 2],
    depth: usize,
}
impl Knots {
    pub fn new(base: usize, ends: [bool; 2]) -> Self {
        Self {
            base,
            ends,
            depth: 2,
        }
    }
    pub fn spans(self) -> usize {
        self.base + self.depth * self.ends.iter().filter(|&&b| b).count()
    }
    pub fn uniform(self) -> bool {
        self.ends == [false; 2]
    }
    pub fn reversed(mut self) -> Self {
        self.ends.reverse();
        self
    }
    pub fn at(self, i: usize) -> f64 {
        let n = self.spans();
        let m = self.base as f64;
        if i == 0 {
            return 0.;
        }
        if i == n {
            return 1.;
        }
        if self.ends[0] && i <= self.depth {
            return 0.25f64.powi((self.depth + 1 - i) as i32) / m;
        }
        if self.ends[1] && n - i <= self.depth {
            return 1. - 0.25f64.powi((self.depth + 1 - (n - i)) as i32) / m;
        }
        (i - self.depth * usize::from(self.ends[0])) as f64 / m
    }
    pub fn span(self, x: f64) -> usize {
        let n = self.spans();
        if self.uniform() {
            return ((x * n as f64) as usize).min(n - 1);
        }
        let (mut l, mut r) = (0, n);
        while l + 1 < r {
            let m = (l + r) / 2;
            if self.at(m) <= x {
                l = m;
            } else {
                r = m;
            }
        }
        l
    }
    pub fn step(self, k: usize) -> f64 {
        if self.uniform() {
            1. / self.base as f64
        } else {
            self.at(k + 1) - self.at(k)
        }
    }
    pub fn half(self, i: usize) -> f64 {
        if i % 2 == 0 {
            self.at(i / 2)
        } else {
            (self.at(i / 2) + self.at(i / 2 + 1)) / 2.
        }
    }
}
