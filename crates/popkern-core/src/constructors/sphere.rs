//! Sphere constructor — proper 1-face BRep.

use crate::topology::RadialLinks;
use std::f64::consts::{PI, TAU};

use crate::error::CoreError;
use crate::geometry::Point3;
use crate::geometry::curve::{CurveGeometry, CurveOnEdge};
use crate::geometry::nurbs_curve::NurbsCurve;
use crate::geometry::surface::{SurfaceGeometry, SurfaceOnFace};
use crate::tolerance::Tolerance;
use crate::topology::{BRep, Edge, Face, HalfEdge, Loop, Vertex};

impl BRep {
    /// Build a sphere as a proper 1-face BRep.
    ///
    /// The sphere is centered at the origin with the given `radius`.
    /// The two vertices (poles) are at (0, 0, -radius) (south) and
    /// (0, 0, radius) (north). A single seam edge runs between the poles
    /// along the prime meridian (x > 0, y = 0).
    ///
    /// # Topology
    ///
    /// V=2, E=1, F=1, L=1, S=1.
    /// Euler check: V - E + F = 2 - 1 + 1 = 2.
    ///
    /// The single face has two half-edges (seam up and seam down) that are
    /// twins of each other, both on the same face. The loop traversal is:
    /// he_seam_up -> he_seam_down -> he_seam_up.
    ///
    /// # Geometry
    ///
    /// - Face: `SurfaceGeometry::Sphere`
    /// - Seam edge: the prime-meridian semicircle (x ≥ 0, y = 0) from
    ///   south to north pole, as an exact rational quadratic NURBS arc
    /// - Pcurves define the UV mapping on the rectangular domain
    ///   `[0, 2pi] x [0, pi]`
    ///
    /// # Errors
    ///
    /// Returns [`CoreError`] if `radius` is not positive,
    /// or if validation fails.
    pub fn sphere(radius: f64, tolerance: Tolerance) -> Result<Self, CoreError> {
        crate::kept_report!({
            if radius <= 0.0 {
                return Err(CoreError::PreconditionFailed(
                    "sphere radius must be positive".into(),
                ));
            }

            let mut brep = BRep::new(tolerance);

            // -- Vertices --
            let v_south = brep.vertices.insert(Vertex {
                position: Point3::new(0.0, 0.0, -radius),
                outgoing: Default::default(),
                name: None,
                tolerance: None,
            });
            let v_north = brep.vertices.insert(Vertex {
                position: Point3::new(0.0, 0.0, radius),
                outgoing: Default::default(),
                name: None,
                tolerance: None,
            });

            // -- Solid / Shell --
            let (_solid_h, shell_h) = brep.add_solid_region(Default::default());

            // -- Face & loop --
            let loop_face = brep.loops.insert(Loop {
                half_edge: Default::default(),
                face: Default::default(),
                vertex: None,
            });

            let f_sphere = brep.faces.insert(Face {
                outer_loop: loop_face,
                inner_loops: Vec::new(),
                back: shell_h.back,
                front: shell_h.front,
                surface: None,
                name: None,
                tolerance: None,
                role: Default::default(),
            });

            brep.loops[loop_face].face = f_sphere;
            brep.set_sides_anchor(shell_h, f_sphere);

            // -- Edge --
            let e_seam = brep.insert_edge_tracked(Edge {
                half_edge: Default::default(),
                curve: None,
                name: None,
                tolerance: None,
                canonical: Default::default(),
                role: Default::default(),
            });

            // -- Half-edges --
            // he_seam_up: south -> north (right seam, u=TAU)
            // he_seam_down: north -> south (left seam, u=0)
            let he_seam_up = brep.half_edges.insert(HalfEdge {
                origin: v_south,
                ring: RadialLinks::alone(),
                next: Default::default(),
                prev: Default::default(),
                edge: e_seam,
                loop_: loop_face,
                pcurve: None,
            });
            let he_seam_down = brep.half_edges.insert(HalfEdge {
                origin: v_north,
                ring: RadialLinks::alone(),
                next: Default::default(),
                prev: Default::default(),
                edge: e_seam,
                loop_: loop_face,
                pcurve: None,
            });

            // -- Wire twins --
            brep.half_edges[he_seam_up].set_mate(he_seam_down);
            brep.half_edges[he_seam_down].set_mate(he_seam_up);

            // -- Wire loop: next/prev --
            brep.half_edges[he_seam_up].next = he_seam_down;
            brep.half_edges[he_seam_up].prev = he_seam_down;
            brep.half_edges[he_seam_down].next = he_seam_up;
            brep.half_edges[he_seam_down].prev = he_seam_up;

            // -- Wire loop -> half_edge --
            brep.loops[loop_face].half_edge = he_seam_up;

            // -- Wire edge -> half_edge --
            brep.edges[e_seam].half_edge = he_seam_up;

            // -- Wire vertex -> outgoing --
            brep.vertices[v_south].outgoing = he_seam_up;
            brep.vertices[v_north].outgoing = he_seam_down;

            // =====================================================================
            // Geometry
            // =====================================================================

            // -- Surface geometry --
            brep.set_face_surface(
                f_sphere,
                Some(SurfaceOnFace {
                    geometry: SurfaceGeometry::Sphere {
                        center: Point3::new(0.0, 0.0, 0.0),
                        radius,
                        axis: crate::geometry::Vec3::Z,
                    },
                    orientation: true,
                }),
            );

            // -- Edge curve --
            // The prime-meridian semicircle from south to north pole
            // (x ≥ 0, y = 0), as an exact rational quadratic arc. The
            // historical pole-to-pole LINE was a chord through the
            // sphere's INTERIOR: every consumer trusting edge geometry
            // saw the chord (measured: the edge-face intersector reported
            // phantom seam×face hits at a cube's face centers — points
            // nowhere near the sphere — split the graph seam there, and
            // the boolean's sphere face lost its true seam borders).
            let w = std::f64::consts::FRAC_1_SQRT_2;
            brep.set_edge_curve(
                e_seam,
                Some(CurveOnEdge {
                    geometry: CurveGeometry::Nurbs(NurbsCurve {
                        degree: 2,
                        knots: vec![0.0, 0.0, 0.0, 0.5, 0.5, 1.0, 1.0, 1.0],
                        control_points: vec![
                            Point3::new(0.0, 0.0, -radius),
                            Point3::new(radius, 0.0, -radius),
                            Point3::new(radius, 0.0, 0.0),
                            Point3::new(radius, 0.0, radius),
                            Point3::new(0.0, 0.0, radius),
                        ],
                        weights: vec![1.0, w, 1.0, w, 1.0],
                    }),
                    t_start: 0.0,
                    t_end: 1.0,
                }),
            );

            // -- Pcurves --
            // UV domain: [0, TAU] x [0, PI]
            // he_seam_up (south->north, right seam): (TAU, PI) -> (TAU, 0)
            // he_seam_down (north->south, left seam): (0, 0) -> (0, PI)
            let line_pcurve = |u0: f64, v0: f64, u1: f64, v1: f64| -> NurbsCurve {
                NurbsCurve {
                    degree: 1,
                    knots: vec![0.0, 0.0, 1.0, 1.0],
                    control_points: vec![Point3::new(u0, v0, 0.0), Point3::new(u1, v1, 0.0)],
                    weights: vec![1.0, 1.0],
                }
            };

            brep.set_fin_pcurve(he_seam_up, Some(line_pcurve(TAU, PI, TAU, 0.0).into()));
            brep.set_fin_pcurve(he_seam_down, Some(line_pcurve(0.0, 0.0, 0.0, PI).into()));

            // The chart's u × v (v colatitude from the north pole) points
            // into the ball: reverse the face, winding and flag together,
            // so its normal points out of the material.
            brep.reverse_body_orientation();

            // =====================================================================
            // Validate
            // =====================================================================
            brep.validate().map_err(CoreError::Validation)?;

            Ok(brep)
        })
    }
}
