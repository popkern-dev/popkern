//! The pieces of a body, each with a region of its own.
//!
//! A boolean can part the workpiece (a slot milled through leaves two), and
//! so can a shell: a box with a ball-shaped void, hollowed, is a box wall
//! and a ball's wall standing free inside it. Filed under one shell the
//! faces of both break Euler's formula, which counts a shell as one piece.

use popkern_math::hash::FastHashMap as HashMap;

use super::{BRep, FaceHandle, FaceSides, ShellHandle};

impl BRep {
    /// Give every edge-connected piece of the body a solid region of its own, the
    /// first piece keeping the one it bounds, and drop the shells no face is
    /// left in. A cavity comes out as a solid turned inside out, for
    /// whoever nests cavities once the trims are final. Returns how
    /// many pieces there are.
    pub fn separate_pieces(&mut self) -> usize {
        let pieces = pieces(self);
        if pieces.len() < 2 {
            return pieces.len();
        }
        let bounds_its_region = |sides: &FaceSides| {
            let region = self.shell_region(sides.back);
            region.and_then(|r| self.region_outer_shell(r)) == Some(sides.back)
        };
        let first = pieces[0].first().and_then(|&f| self.face_sides(f));
        let kept = first.filter(bounds_its_region);
        for (k, faces) in pieces.iter().enumerate() {
            let sides = match kept.filter(|_| k == 0) {
                Some(sides) => sides,
                None => self.add_solid_region(faces[0]).1,
            };
            for &face in faces {
                self.set_face_sides(face, sides);
            }
            self.set_sides_anchor(sides, faces[0]);
        }
        drop_empty_shells(self);
        pieces.len()
    }
}

/// The faces joined through edges, each piece's in the body's order.
fn pieces(brep: &BRep) -> Vec<Vec<FaceHandle>> {
    let faces: Vec<FaceHandle> = brep.faces.keys().collect();
    let index: HashMap<_, usize> = faces.iter().enumerate().map(|(i, &f)| (f, i)).collect();
    let mut parent: Vec<usize> = (0..faces.len()).collect();
    fn find(parent: &mut [usize], mut i: usize) -> usize {
        while parent[i] != i {
            parent[i] = parent[parent[i]];
            i = parent[i];
        }
        i
    }
    let face_of = |h| Some(brep.loops.get(brep.half_edges.get(h)?.loop_)?.face);
    for (h, fin) in brep.half_edges.iter() {
        let beside = fin.mate().and_then(face_of).zip(face_of(h));
        let Some((&a, &b)) = beside.and_then(|(f, g)| index.get(&g).zip(index.get(&f))) else {
            continue;
        };
        let (a, b) = (find(&mut parent, a), find(&mut parent, b));
        parent[a] = b;
    }
    let mut piece_of: HashMap<usize, usize> = HashMap::default();
    let mut pieces: Vec<Vec<FaceHandle>> = Vec::new();
    for (i, &face) in faces.iter().enumerate() {
        let root = find(&mut parent, i);
        let k = *piece_of.entry(root).or_insert_with(|| {
            pieces.push(Vec::new());
            pieces.len() - 1
        });
        pieces[k].push(face);
    }
    pieces
}

/// Drop the shells no face has a side in, and the cavities they bounded.
fn drop_empty_shells(brep: &mut BRep) {
    let empty: Vec<ShellHandle> = brep
        .shells
        .keys()
        .filter(|&s| !brep.faces.values().any(|f| f.back == s || f.front == s))
        .collect();
    for shell in empty {
        let region = brep.shell_region(shell);
        brep.take_shell(shell);
        let Some(region) = region.filter(|&r| r != brep.outside) else {
            continue;
        };
        if !brep.shells.values().any(|s| s.region == region) {
            brep.take_region(region);
        }
    }
}
