use super::*;

impl Complex {
    /// Each copied vertex must have one disc of layer quads. Its link is
    /// either a connected cycle or a connected path with two boundary ends.
    fn links(&self, sheet: &Map<Face, usize>) -> Result<(Set<usize>, usize)> {
        let mut link = Map::<usize, Map<usize, Set<usize>>>::new();
        for f in sheet.keys() {
            let q = self.cycle[f];
            for i in 0..4 {
                let graph = link.entry(q[i]).or_default();
                let (a, b) = (q[(i + 1) % 4], q[(i + 3) % 4]);
                if !graph.entry(a).or_default().insert(b) {
                    return Err("duplicate sheet sector");
                }
                graph.entry(b).or_default().insert(a);
            }
        }
        let mut exits = 0;
        for (&v, g) in &link {
            let mut ends = 0;
            for (&w, other) in g {
                match other.len() {
                    2 => (),
                    1 if self.boundary.contains_key(&key([v, w])) => ends += 1,
                    _ => return Err("crossing sheet or open interior rim"),
                }
            }
            if ends != 0 && ends != 2 {
                return Err("branched sheet rim");
            }
            exits += ends;
            let mut connected = Set::new();
            let mut stack = vec![*g.keys().next().unwrap()];
            while let Some(w) = stack.pop() {
                if connected.insert(w) {
                    stack.extend(&g[&w]);
                }
            }
            if connected.len() != g.len() {
                return Err("pinched layer vertex");
            }
        }
        Ok((link.into_keys().collect(), exits / 2))
    }

    /// Flood vertex stars without traversing a layer face. There must be
    /// exactly one inset owner on every layer face at all four corners.
    fn split(&self, v: usize, cells: &[Cell], sheet: &Map<Face, usize>) -> Result<Set<usize>> {
        let mut incident = Set::new();
        for &c in &self.vertex_cells[&v] {
            for q in cycles(&cells[c]) {
                let f = key(q);
                if f.contains(&v) && sheet.contains_key(&f) {
                    incident.insert(f);
                }
            }
        }
        let mut todo: Vec<_> = incident.iter().map(|f| sheet[f]).collect();
        let mut inset = Set::new();
        while let Some(c) = todo.pop() {
            if inset.insert(c) {
                for q in cycles(&cells[c]) {
                    let f = key(q);
                    if f.contains(&v) && !incident.contains(&f) {
                        todo.extend(&self.owners[&f]);
                    }
                }
            }
        }
        for f in incident {
            if self.owners[&f].iter().filter(|c| inset.contains(c)).count() != 1 {
                return Err("non-separating layer");
            }
        }
        Ok(inset)
    }

    pub(super) fn insert(
        &self,
        cells: &[Cell],
        sheet: &Map<Face, usize>,
    ) -> Result<(Vec<Cell>, Map<usize, usize>)> {
        let mut output = cells.to_vec();
        let mut copy = Map::new();
        if sheet.is_empty() {
            return Ok((output, copy));
        }
        let (vertices, exits) = self.links(sheet)?;
        let mut id = *self.vertex_cells.keys().next_back().unwrap();
        for v in vertices {
            id = id.checked_add(1).ok_or("vertex ID overflow")?;
            copy.insert(v, id);
            for c in self.split(v, cells, sheet)? {
                for w in &mut output[c] {
                    if *w == v {
                        *w = id;
                    }
                }
            }
        }
        for (&f, &owner) in sheet {
            let [a, b, d, c] = cycles(&cells[owner])
                .into_iter()
                .find(|q| key(*q) == f)
                .ok_or("missing half-face")?;
            output.push([copy[&a], copy[&b], copy[&c], copy[&d], a, b, c, d]);
        }
        let after = Self::build(&output)?;
        let exterior = |m: &Self| m.owners.values().filter(|o| o.len() == 1).count();
        if exterior(&after) != exterior(self) + exits {
            return Err("unexpected layer boundary");
        }
        Ok((output, copy.into_iter().map(|(a, b)| (b, a)).collect()))
    }
}
