//! The edit journal's shadow check (PK-1394): in builds with debug
//! assertions a mark keeps every vertex position, edge curve, face
//! surface and fin pcurve and origin, and reading the changes compares them. A value
//! changed without a stamp is a write that bypassed the journal's
//! setters where the source scan (`structural_geometry_writers`) could
//! not see it: the check panics with the entity and the field, so the
//! test suite is the ratchet's negative control. Release builds keep no
//! values and check nothing.

use crate::topology::BRep;
use crate::topology::edit_journal::Changes;

/// The values a mark kept (debug builds only).
#[derive(Debug, Clone)]
pub(crate) struct Shadow {
    #[cfg(debug_assertions)]
    values: Box<BRepValues>,
}

#[cfg(debug_assertions)]
#[derive(Debug, Clone)]
struct BRepValues {
    positions: slotmap::SecondaryMap<crate::topology::VertexHandle, crate::geometry::Point3>,
    curves: slotmap::SecondaryMap<
        crate::topology::EdgeHandle,
        Option<crate::geometry::curve::CurveOnEdge>,
    >,
    surfaces: slotmap::SecondaryMap<
        crate::topology::FaceHandle,
        Option<crate::geometry::surface::SurfaceOnFace>,
    >,
    fins: slotmap::SecondaryMap<
        crate::topology::HalfEdgeHandle,
        (
            crate::topology::VertexHandle,
            Option<crate::geometry::pcurve::Pcurve>,
        ),
    >,
}

impl Shadow {
    /// The body's values, when the check runs.
    #[cfg(debug_assertions)]
    pub(crate) fn take(brep: &BRep) -> Option<Shadow> {
        use crate::mechanism::{Mechanism, enabled};
        if !enabled(Mechanism::EditJournalShadow) {
            return None;
        }
        let values = BRepValues {
            positions: brep.vertices.iter().map(|(h, v)| (h, v.position)).collect(),
            curves: brep
                .edges
                .iter()
                .map(|(h, e)| (h, e.curve.clone()))
                .collect(),
            surfaces: brep
                .faces
                .iter()
                .map(|(h, f)| (h, f.surface.clone()))
                .collect(),
            fins: brep
                .half_edges
                .iter()
                .map(|(h, he)| (h, (he.origin, he.pcurve.clone())))
                .collect(),
        };
        Some(Shadow {
            values: Box::new(values),
        })
    }

    /// No values in a release build.
    #[cfg(not(debug_assertions))]
    pub(crate) fn take(_brep: &BRep) -> Option<Shadow> {
        None
    }

    /// Panic on a value changed without a stamp.
    #[cfg(debug_assertions)]
    pub(crate) fn check(&self, brep: &BRep, changes: &Changes) {
        use crate::mechanism::{Mechanism, enabled};
        if !enabled(Mechanism::EditJournalShadow) {
            return;
        }
        let v = &self.values;
        for (h, p) in &v.positions {
            if let Some(now) = brep.vertices.get(h)
                && now.position != *p
                && !changes.moved_vertices.contains(&h)
            {
                bypassed("vertex position", format!("{h:?}"));
            }
        }
        for (h, c) in &v.curves {
            if let Some(now) = brep.edges.get(h)
                && now.curve != *c
                && !changes.curves.contains(&h)
            {
                bypassed("edge curve", format!("{h:?}"));
            }
        }
        for (h, surface) in &v.surfaces {
            if let Some(now) = brep.faces.get(h)
                && now.surface != *surface
                && !changes.surfaces.contains(&h)
            {
                bypassed("face surface", format!("{h:?}"));
            }
        }
        for (h, (origin, pc)) in &v.fins {
            if let Some(now) = brep.half_edges.get(h)
                && (now.origin != *origin || now.pcurve != *pc)
                && !changes.fins.contains(&h)
            {
                bypassed("fin pcurve or origin", format!("{h:?}"));
            }
        }
    }

    /// Nothing to check in a release build.
    #[cfg(not(debug_assertions))]
    pub(crate) fn check(&self, _brep: &BRep, _changes: &Changes) {}
}

#[cfg(debug_assertions)]
fn bypassed(field: &str, entity: String) {
    // A debug-build invariant, as `debug_assert!`: the write that
    // bypassed the journal is a defect to fix at its site.
    panic!(
        "edit journal: {field} of {entity} changed without a stamp (a write \
         bypassed the journal's setters; PK-1394)"
    );
}
