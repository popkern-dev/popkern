//! Cone constructor — proper 2-face BRep.
use crate::topology::RadialLinks;
use popkern_math::PortableMath;
use std::f64::consts::{FRAC_1_SQRT_2, FRAC_PI_2, PI, TAU};

use crate::error::CoreError;
use crate::geometry::curve::{CurveGeometry, CurveOnEdge};
use crate::geometry::nurbs_curve::NurbsCurve;
use crate::geometry::surface::{SurfaceGeometry, SurfaceOnFace};
use crate::geometry::{Point3, Vec3};
use crate::topology::{BRep, Edge, Face, HalfEdge, Loop, Vertex};

/// Build a degree-2 NURBS full-circle in the XY plane at height `z`.
fn xy_circle_nurbs(radius: f64, z: f64) -> NurbsCurve {
    let r = radius;
    let w = FRAC_1_SQRT_2;
    NurbsCurve {
        degree: 2,
        knots: vec![
            0.0,
            0.0,
            0.0,
            FRAC_PI_2,
            FRAC_PI_2,
            PI,
            PI,
            PI + FRAC_PI_2,
            PI + FRAC_PI_2,
            TAU,
            TAU,
            TAU,
        ],
        control_points: vec![
            Point3::new(r, 0.0, z),
            Point3::new(r, r, z),
            Point3::new(0.0, r, z),
            Point3::new(-r, r, z),
            Point3::new(-r, 0.0, z),
            Point3::new(-r, -r, z),
            Point3::new(0.0, -r, z),
            Point3::new(r, -r, z),
            Point3::new(r, 0.0, z),
        ],
        weights: vec![1.0, w, 1.0, w, 1.0, w, 1.0, w, 1.0],
    }
}

/// Build a degree-2 rational NURBS circle pcurve in the cap's UV plane.
///
/// The cap face's plane has `u_axis=(1,0,0), v_axis=(0,-1,0)`, so UV is
/// (x, −y). The pcurve is a circle of `radius` at the UV origin.
fn cap_circle_pcurve(radius: f64) -> NurbsCurve {
    let r = radius;
    let w = FRAC_1_SQRT_2;
    NurbsCurve {
        degree: 2,
        knots: vec![
            0.0, 0.0, 0.0, 0.25, 0.25, 0.5, 0.5, 0.75, 0.75, 1.0, 1.0, 1.0,
        ],
        control_points: vec![
            Point3::new(r, 0.0, 0.0),
            Point3::new(r, r, 0.0),
            Point3::new(0.0, r, 0.0),
            Point3::new(-r, r, 0.0),
            Point3::new(-r, 0.0, 0.0),
            Point3::new(-r, -r, 0.0),
            Point3::new(0.0, -r, 0.0),
            Point3::new(r, -r, 0.0),
            Point3::new(r, 0.0, 0.0),
        ],
        weights: vec![1.0, w, 1.0, w, 1.0, w, 1.0, w, 1.0],
    }
}

impl BRep {
    /// Build a cone as a proper 2-face BRep.
    ///
    /// The cone has its base centered at the origin in the XY plane and its
    /// apex at `(0, 0, height)`. The base circle has the given `radius`.
    ///
    /// # Topology
    ///
    /// V=2, E=2, F=2, L=2, S=1.
    /// Euler check: V - E + F = 2 - 2 + 2 = 2.
    ///
    /// Two faces: one lateral conical face and one planar base cap.
    /// The lateral face has a 3-half-edge loop (one base arc + two seam edges).
    /// The seam edge's two half-edges are both on the lateral face (they are
    /// twins of each other). The cap face has a single-half-edge self-loop.
    ///
    /// # Geometry
    ///
    /// - Lateral face: `SurfaceGeometry::Cone`
    /// - Base cap: `SurfaceGeometry::Plane`
    /// - Base circle edge: degree-2 NURBS full circle
    /// - Seam edge: `CurveGeometry::Line`
    /// - All half-edges carry pcurves
    ///
    /// # Errors
    ///
    /// Returns [`CoreError`] if `radius` or `height` is not positive,
    /// or if validation fails.
    pub fn cone(radius: f64, height: f64) -> Result<Self, CoreError> {
        crate::kept_report!(made {
            if radius <= 0.0 {
                return Err(CoreError::PreconditionFailed(
                    "cone radius must be positive".into(),
                ));
            }
            if height <= 0.0 {
                return Err(CoreError::PreconditionFailed(
                    "cone height must be positive".into(),
                ));
            }

            let mut brep = BRep::new();
            let h = height;

            // -- Vertices --
            let v_base = brep.vertices.insert(Vertex {
                position: Point3::new(radius, 0.0, 0.0),
                outgoing: Default::default(),
                name: None,
                tolerance: None,
            });
            let v_apex = brep.vertices.insert(Vertex {
                position: Point3::new(0.0, 0.0, h),
                outgoing: Default::default(),
                name: None,
                tolerance: None,
            });

            // -- Solid / Shell --
            let (_solid_h, shell_h) = brep.add_solid_region(Default::default());

            // -- Faces & loops --
            let loop_lateral = brep.loops.insert(Loop {
                half_edge: Default::default(),
                face: Default::default(),
                vertex: None,
            });
            let loop_cap = brep.loops.insert(Loop {
                half_edge: Default::default(),
                face: Default::default(),
                vertex: None,
            });

            let f_lateral = brep.faces.insert(Face {
                outer_loop: loop_lateral,
                inner_loops: Vec::new(),
                back: shell_h.back,
                front: shell_h.front,
                surface: None,
                name: None,
                tolerance: None,
                role: Default::default(),
            });
            let f_cap = brep.faces.insert(Face {
                outer_loop: loop_cap,
                inner_loops: Vec::new(),
                back: shell_h.back,
                front: shell_h.front,
                surface: None,
                name: None,
                tolerance: None,
                role: Default::default(),
            });

            brep.loops.at(loop_lateral).face = f_lateral;
            brep.loops.at(loop_cap).face = f_cap;
            brep.set_sides_anchor(shell_h, f_lateral);

            // -- Edges --
            let e_base_circle = brep.insert_edge_tracked(Edge {
                half_edge: Default::default(),
                curve: None,
                name: None,
                tolerance: None,
                canonical: Default::default(),
                role: Default::default(),
            });
            let e_seam = brep.insert_edge_tracked(Edge {
                half_edge: Default::default(),
                curve: None,
                name: None,
                tolerance: None,
                canonical: Default::default(),
                role: Default::default(),
            });

            // -- Half-edges --
            // Lateral face loop (3 half-edges):
            //   he_base_arc -> he_seam_up -> he_seam_down -> he_base_arc
            let he_base_arc = brep.half_edges.insert(HalfEdge {
                origin: v_base,
                ring: RadialLinks::alone(),
                next: Default::default(),
                prev: Default::default(),
                edge: e_base_circle,
                loop_: loop_lateral,
                pcurve: None,
            });
            let he_seam_up = brep.half_edges.insert(HalfEdge {
                origin: v_base,
                ring: RadialLinks::alone(),
                next: Default::default(),
                prev: Default::default(),
                edge: e_seam,
                loop_: loop_lateral,
                pcurve: None,
            });
            let he_seam_down = brep.half_edges.insert(HalfEdge {
                origin: v_apex,
                ring: RadialLinks::alone(),
                next: Default::default(),
                prev: Default::default(),
                edge: e_seam,
                loop_: loop_lateral,
                pcurve: None,
            });

            // Cap face loop (1 half-edge, self-loop):
            let he_base_cap = brep.half_edges.insert(HalfEdge {
                origin: v_base,
                ring: RadialLinks::alone(),
                next: Default::default(),
                prev: Default::default(),
                edge: e_base_circle,
                loop_: loop_cap,
                pcurve: None,
            });

            // -- Wire twins --
            brep.half_edges.at(he_base_arc).set_mate(he_base_cap);
            brep.half_edges.at(he_base_cap).set_mate(he_base_arc);
            brep.half_edges.at(he_seam_up).set_mate(he_seam_down);
            brep.half_edges.at(he_seam_down).set_mate(he_seam_up);

            // -- Wire lateral loop: next/prev --
            brep.half_edges.at(he_base_arc).next = he_seam_up;
            brep.half_edges.at(he_base_arc).prev = he_seam_down;
            brep.half_edges.at(he_seam_up).next = he_seam_down;
            brep.half_edges.at(he_seam_up).prev = he_base_arc;
            brep.half_edges.at(he_seam_down).next = he_base_arc;
            brep.half_edges.at(he_seam_down).prev = he_seam_up;

            // -- Wire cap self-loop --
            brep.half_edges.at(he_base_cap).next = he_base_cap;
            brep.half_edges.at(he_base_cap).prev = he_base_cap;

            // -- Wire loop -> half_edge --
            brep.loops.at(loop_lateral).half_edge = he_base_arc;
            brep.loops.at(loop_cap).half_edge = he_base_cap;

            // -- Wire edge -> half_edge --
            // CONTRACT (closed edges, see recompute_face_pcurves): the
            // canonical `half_edge` traverses the stored curve FORWARD.
            // The base circle runs CCW seen from above. Interior-left under
            // the outward normal decides each use: the lateral (interior
            // above the rim, normal tilted outward) runs it CCW — forward,
            // canonical — and the cap (normal -z) runs it CW. The cap used
            // to be the canonical side, which wired BOTH uses backwards;
            // the lateral's pole-encircling loop is unmeasurable by the
            // winding audit and the cap's chart (u × v = +z against its -z
            // normal) hid the reversal, so every shell, offset and boolean
            // of a cone inherited an inverted base rim (PK-881).
            brep.edges.at(e_base_circle).half_edge = he_base_arc;
            brep.edges.at(e_seam).half_edge = he_seam_up;

            // -- Wire vertex -> outgoing --
            brep.vertices.at(v_base).outgoing = he_base_arc;
            brep.vertices.at(v_apex).outgoing = he_seam_down;

            // =====================================================================
            // Geometry
            // =====================================================================

            // -- Surface geometry --
            let half_angle = (radius / height).patan();
            brep.set_face_surface(
                f_lateral,
                Some(SurfaceOnFace {
                    geometry: SurfaceGeometry::Cone {
                        apex: Point3::new(0.0, 0.0, h),
                        axis: Vec3::new(0.0, 0.0, -1.0),
                        half_angle,
                    },
                    orientation: true,
                }),
            );
            brep.set_face_surface(
                f_cap,
                Some(SurfaceOnFace {
                    // Chart-true: u × v = the -z normal. The CW rim then winds
                    // CCW in (u, v) = (x, -y), as the flag says.
                    geometry: SurfaceGeometry::Plane {
                        origin: Point3::new(0.0, 0.0, 0.0),
                        normal: Vec3::new(0.0, 0.0, -1.0),
                        u_axis: Vec3::new(1.0, 0.0, 0.0),
                        v_axis: Vec3::new(0.0, -1.0, 0.0),
                    },
                    orientation: true,
                }),
            );

            // -- Edge curves --
            brep.set_edge_curve(
                e_base_circle,
                Some(CurveOnEdge {
                    geometry: CurveGeometry::Nurbs(xy_circle_nurbs(radius, 0.0)),
                    t_start: 0.0,
                    t_end: TAU,
                }),
            );
            brep.set_edge_curve(
                e_seam,
                Some(CurveOnEdge {
                    geometry: CurveGeometry::Line {
                        origin: Point3::new(radius, 0.0, 0.0),
                        direction: Vec3::new(-radius, 0.0, h),
                    },
                    t_start: 0.0,
                    t_end: 1.0,
                }),
            );

            // -- Pcurves --
            // Lateral face pcurves (the chart's u runs CW seen from above —
            // axis (0,0,-1) puts perp2 at -ŷ — so the CCW base arc runs u
            // DOWN; the loop winds CCW in (u, v), as the flag says):
            //   he_base_arc:   (TAU, height) -> (0, height)
            //   he_seam_up:    (0, height) -> (0, 0)       (apex at v=0)
            //   he_seam_down:  (TAU, 0) -> (TAU, height)   (apex at v=0)
            let line_pcurve = |u0: f64, v0: f64, u1: f64, v1: f64| -> NurbsCurve {
                NurbsCurve {
                    degree: 1,
                    knots: vec![0.0, 0.0, 1.0, 1.0],
                    control_points: vec![Point3::new(u0, v0, 0.0), Point3::new(u1, v1, 0.0)],
                    weights: vec![1.0, 1.0],
                }
            };

            brep.set_fin_pcurve(he_base_arc, Some(line_pcurve(TAU, h, 0.0, h).into()));
            brep.set_fin_pcurve(he_seam_up, Some(line_pcurve(0.0, h, 0.0, 0.0).into()));
            brep.set_fin_pcurve(he_seam_down, Some(line_pcurve(TAU, 0.0, TAU, h).into()));

            // Cap face pcurve: degree-2 rational NURBS circle, CCW in the
            // cap's (x, -y) chart = the rim's CW traversal.
            brep.set_fin_pcurve(he_base_cap, Some(cap_circle_pcurve(radius).into()));

            // =====================================================================
            // Validate
            // =====================================================================
            brep.validate().map_err(CoreError::Validation)?;

            Ok(brep)
        })
    }
}

#[cfg(test)]
#[path = "cone_tests.rs"]
mod tests;
