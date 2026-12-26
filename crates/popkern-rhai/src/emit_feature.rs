//! One statement per feature: the canonical Rhai spelling of every
//! feature the skin can record. Features the skin has no spelling for
//! decline with `NotApplicable` naming the feature — never silently
//! dropped.

use popkern_history::feature::{
    AxisDesc, BoolOpKind, Feature, JoinStyleKind, OperationMode, RevolveEnd as TreeRevolveEnd,
    ShellDirectionKind, TrimPolicyKind,
};
use popkern_history::feature_blend::ChamferKindDesc;
use popkern_history::feature_sketch::SketchPayload;
use popkern_history::feature_transform::RigidMotionDesc;
use popkern_history::node::FeatureNode;
use popkern_script::Model;

use crate::emit::EmitError;
use crate::emit_spelling::{Speller, label_option, options, plane, quoted, scalar, shape, vec3};

#[path = "emit_feature_drive.rs"]
mod emit_feature_drive;
#[path = "emit_feature_fastener.rs"]
mod emit_feature_fastener;
#[path = "emit_feature_generative.rs"]
mod emit_feature_generative;
#[path = "emit_feature_hinge.rs"]
mod emit_feature_hinge;
#[path = "emit_feature_primitive.rs"]
mod emit_feature_primitive;

/// The receiver expression and the statement's right-hand side for a
/// feature, plus whether the served body is a new one.
pub struct Statement {
    /// Right-hand side after the receiver (`.extrude(blind(0.4), #{..})`).
    pub call: String,
    /// `true` when the call starts a body (`m.profile(..)...sketch(..)`).
    pub starts_body: bool,
}

/// The body owning the feature that minted `operation` (loft sections
/// name their sketch's operation; that sketch's node carries the body).
fn body_of_operation(
    tree: &popkern_history::FeatureTree,
    operation: popkern_core::naming::OperationId,
) -> Option<popkern_history::node::BodyId> {
    tree.timeline()
        .iter()
        .filter_map(|id| tree.feature(*id))
        .find(|n| n.operation_id == operation)
        .map(|n| n.body)
}

/// An axis; a literal origin is recorded in SI and spelled in `unit`.
pub(super) fn axis(
    spell: Speller<'_>,
    axis: &AxisDesc,
    unit: popkern_history::unit::Unit,
) -> Result<String, EmitError> {
    Ok(match axis {
        AxisDesc::Literal { origin, direction } => format!(
            "axis_at({}, {})",
            vec3(origin.map(|c| crate::emit_spelling::display_value(unit, c))),
            vec3(*direction)
        ),
        AxisDesc::Edge(edge) => {
            format!(
                "axis({})",
                spell("axis", std::slice::from_ref(edge), false)?
            )
        }
    })
}

/// The statement for `node`. `tool_var` names the tool body of a
/// boolean; `end_owner` is the other body a feature names: the one
/// owning an extrude's or revolve's end face, or a sweep's or pipe's
/// path edge, when that is not the feature's own body.
pub fn statement(
    model: &Model,
    node: &FeatureNode,
    tool_var: &dyn Fn(popkern_history::node::BodyId) -> String,
    end_owner: Option<popkern_history::node::BodyId>,
    spell: Speller<'_>,
) -> Result<Statement, EmitError> {
    let tree = model.tree();
    let label = node.label.as_str();
    let context = label;
    let op = node.feature.operation_label();
    let decline = |detail: &str| EmitError::not_applicable(label, op, detail);
    if node.suppress_if.is_some() {
        return Err(decline("suppress_if has no spelling in the skin"));
    }
    let call = match &node.feature {
        Feature::Sketch {
            plane: p,
            sketch_data,
        } => {
            let profile = match sketch_data {
                SketchPayload::Analytic(profile) => profile,
                SketchPayload::Constraint(_) => {
                    return Err(decline(
                        "constraint sketches are not spelled by the skin yet",
                    ));
                }
            };
            return Ok(Statement {
                call: format!(
                    "m.profile({}){}.sketch({})",
                    plane(model, p, spell, context)?,
                    shape(tree, profile, context)?,
                    quoted(label)
                ),
                starts_body: true,
            });
        }
        Feature::Extrude {
            direction,
            end_condition: end,
            mode,
            draft_angle,
            second_direction,
            ..
        } => {
            if direction.is_some() || draft_angle.is_some() || second_direction.is_some() {
                return Err(decline(
                    "extrude direction / draft / second direction have no spelling in the skin",
                ));
            }
            let mut pairs = vec![label_option(label)];
            match mode {
                OperationMode::NewBody => {}
                OperationMode::Boss => pairs.push(("mode", quoted("boss"))),
                OperationMode::Cut => pairs.push(("mode", quoted("cut"))),
            }
            format!(
                ".extrude({}{})",
                crate::emit_spelling::end_condition(
                    model,
                    spell,
                    end,
                    end_owner.map(tool_var),
                    context
                )?,
                options(pairs)
            )
        }
        Feature::Revolve {
            axis: a,
            end_condition: end,
            mode,
            ..
        } => {
            let mut pairs = vec![label_option(label)];
            match mode {
                OperationMode::NewBody => {}
                OperationMode::Boss => pairs.push(("mode", quoted("boss"))),
                OperationMode::Cut => pairs.push(("mode", quoted("cut"))),
            }
            let end = match end {
                TreeRevolveEnd::Blind { angle } => {
                    format!("blind({})", scalar(tree, *angle, context)?)
                }
                TreeRevolveEnd::FullCircle => "full_circle()".into(),
                TreeRevolveEnd::MidPlane { half_angle } => {
                    format!("mid_plane({})", scalar(tree, *half_angle, context)?)
                }
                TreeRevolveEnd::UpToSurface { face } => format!(
                    "up_to_surface({}{})",
                    end_owner
                        .map(|b| format!("{}, ", tool_var(b)))
                        .unwrap_or_default(),
                    spell("end_face", std::slice::from_ref(face), true)?
                ),
            };
            format!(
                ".revolve({}, {}{})",
                axis(spell, a, model.length_unit())?,
                end,
                options(pairs)
            )
        }
        Feature::Sweep {
            path_edge,
            twist,
            mode,
            path: chained,
            ..
        } => {
            if !matches!(mode, OperationMode::NewBody) {
                return Err(decline("sweep boss/cut modes have no spelling in the skin"));
            }
            // The path edge is verified against the path body's state
            // (the emitter's other-body check).
            let path =
                end_owner.ok_or_else(|| decline("the sweep's path body is not in the timeline"))?;
            let mut pairs = vec![label_option(label)];
            let twist = scalar(tree, *twist, context)?;
            if twist != "0" {
                pairs.push(("twist", twist));
            }
            let mut edges = vec![path_edge.clone()];
            if let Some(chained) = chained {
                edges.extend(chained.more_edges.iter().cloned());
                if chained.corner == popkern_history::feature_sweep_path::SweepCorner::Round {
                    pairs.push(("corner", quoted("round")));
                }
            }
            format!(
                ".sweep({}, {}{})",
                tool_var(path),
                spell("path_edge", &edges, false)?,
                options(pairs)
            )
        }
        Feature::Loft {
            sections,
            closed,
            mode,
        } => {
            if !matches!(mode, OperationMode::NewBody) {
                return Err(decline("loft boss/cut modes have no spelling in the skin"));
            }
            let vars = sections
                .iter()
                .map(|s| {
                    body_of_operation(tree, s.operation)
                        .map(tool_var)
                        .ok_or_else(|| {
                            EmitError::not_applicable(
                                label,
                                op,
                                "a loft section's sketch is not in the timeline",
                            )
                        })
                })
                .collect::<Result<Vec<_>, _>>()?;
            let mut pairs = Vec::new();
            if *closed {
                pairs.push(("closed", "true".to_string()));
            }
            pairs.push(label_option(label));
            // Model-level call: sections are sketch bodies, so the
            // statement starts (re-binds) the first section's body.
            return Ok(Statement {
                call: format!("m.loft([{}]{})", vars.join(", "), options(pairs)),
                starts_body: true,
            });
        }
        Feature::Pipe {
            path_edge,
            radius,
            mode,
        } => {
            if !matches!(mode, OperationMode::NewBody) {
                return Err(decline("pipe boss/cut modes have no spelling in the skin"));
            }
            // The tube is a new body called on the path body.
            let path =
                end_owner.ok_or_else(|| decline("the pipe's path body is not in the timeline"))?;
            return Ok(Statement {
                call: format!(
                    "{}.pipe({}, {}{})",
                    tool_var(path),
                    spell("path_edge", std::slice::from_ref(path_edge), false)?,
                    scalar(tree, *radius, context)?,
                    options(vec![label_option(label)])
                ),
                starts_body: true,
            });
        }
        Feature::HelicalSweep {
            axis: a,
            start_radius,
            end_radius,
            pitch,
            turns,
            start_angle,
            left_handed,
            mode,
            ..
        } => {
            if !matches!(mode, OperationMode::NewBody) {
                return Err(decline(
                    "helical_sweep boss/cut modes have no spelling in the skin",
                ));
            }
            let r = scalar(tree, *start_radius, context)?;
            let taper = scalar(tree, *end_radius, context)?;
            let phase = scalar(tree, *start_angle, context)?;
            let mut pairs = Vec::new();
            if taper != r {
                pairs.push(("taper_to", taper));
            }
            if phase != "0" {
                pairs.push(("start_angle", phase));
            }
            if *left_handed {
                pairs.push(("left_hand", "true".to_string()));
            }
            pairs.push(label_option(label));
            format!(
                ".helical_sweep({}, {}, {}, {}{})",
                axis(spell, a, model.length_unit())?,
                r,
                scalar(tree, *pitch, context)?,
                scalar(tree, *turns, context)?,
                options(pairs)
            )
        }
        Feature::Fastener { .. } => {
            return emit_feature_fastener::fastener_statement(tree, context, label, &node.feature);
        }
        Feature::Primitive(desc) => {
            if let popkern_history::feature_primitive::PrimitiveShape::SheetFill { edges } =
                &desc.shape
            {
                // The fill names its wire and spells the edges on it.
                let wire =
                    end_owner.ok_or_else(|| decline("the fill's wire is not in the timeline"))?;
                return Ok(Statement {
                    call: format!(
                        "m.sheet_fill({}, {}{})",
                        tool_var(wire),
                        spell("fill_edges", edges, false)?,
                        options(vec![label_option(label)])
                    ),
                    starts_body: true,
                });
            }
            return emit_feature_primitive::primitive_statement(
                tree,
                model.length_unit(),
                context,
                label,
                desc,
            );
        }
        Feature::Generative { spec } => {
            emit_feature_generative::generative_call(tree, context, label, spell, spec)?
        }
        Feature::Hinge { .. } | Feature::LivingHinge { .. } => {
            return emit_feature_hinge::hinge_statement(tree, context, label, &node.feature);
        }
        Feature::SeamHinge { .. } => {
            match emit_feature_hinge::seam_hinge_call(tree, context, label, &node.feature)? {
                Ok(call) => call,
                Err(statement) => return Ok(statement),
            }
        }
        Feature::DriveRecess(d) => {
            emit_feature_drive::drive_call(tree, model.length_unit(), context, label, spell, d)?
        }
        Feature::TappedHole { .. } | Feature::ClearanceHole { .. } => {
            emit_feature_fastener::hole_call(
                tree,
                model.length_unit(),
                context,
                label,
                spell,
                &node.feature,
            )?
        }
        Feature::Fillet {
            edges,
            radius,
            recipe,
        } if !recipe.edge_radii.is_empty() => emit_feature_groups::fillet_each_call(
            model, context, spell, label, edges, *radius, recipe,
        )?,
        Feature::Fillet {
            edges,
            radius,
            recipe,
        } => format!(
            ".fillet({}, {}{})",
            spell("edges", edges, false)?,
            scalar(tree, *radius, context)?,
            emit_feature_groups::fillet_options(model, recipe, label, context, spell)?
        ),
        Feature::Chamfer {
            edges,
            distance,
            kind,
            corner,
        } => {
            let mut pairs = vec![label_option(label)];
            // Scripts close corners flat unless told: an apex corner
            // (and every tree saved before the choice) spells it out.
            if *corner == popkern_history::ChamferCornerDesc::Apex {
                pairs.push(("corner", "\"apex\"".to_string()));
            }
            match kind {
                ChamferKindDesc::Equal => {}
                ChamferKindDesc::TwoDistance { face, distance_2 } => pairs.push((
                    "kind",
                    format!(
                        "two_distance({}, {})",
                        spell("face", std::slice::from_ref(face), true)?,
                        scalar(tree, *distance_2, context)?
                    ),
                )),
                ChamferKindDesc::DistanceAngle { face, angle } => pairs.push((
                    "kind",
                    format!(
                        "distance_angle({}, {})",
                        spell("face", std::slice::from_ref(face), true)?,
                        scalar(tree, *angle, context)?
                    ),
                )),
            }
            format!(
                ".chamfer({}, {}{})",
                spell("edges", edges, false)?,
                scalar(tree, *distance, context)?,
                options(pairs)
            )
        }
        Feature::Shell {
            faces_to_remove,
            thickness,
            direction,
            join_style,
            trim_policy,
        } => {
            let mut pairs = vec![label_option(label)];
            match direction {
                ShellDirectionKind::Inward => {}
                ShellDirectionKind::Outward => pairs.push(("direction", quoted("outward"))),
                ShellDirectionKind::Midplane => pairs.push(("direction", quoted("midplane"))),
            }
            if matches!(join_style, JoinStyleKind::Intersection) {
                pairs.push(("join", quoted("intersection")));
            }
            if matches!(trim_policy, TrimPolicyKind::Decline) {
                pairs.push(("trim", quoted("decline")));
            }
            format!(
                ".shell({}, {}{})",
                spell("faces_to_remove", faces_to_remove, true)?,
                scalar(tree, *thickness, context)?,
                options(pairs)
            )
        }
        Feature::Boolean {
            operation,
            tool_body,
            non_manifold,
            fit,
        } => {
            let verb = match operation {
                BoolOpKind::Union => "union",
                BoolOpKind::Subtraction => "subtract",
                BoolOpKind::Intersection => "intersect",
            };
            let mut pairs = vec![label_option(label)];
            let unit = model.length_unit();
            pairs.extend(crate::partition_api::boolean_spelling(
                *non_manifold,
                *fit,
                unit,
            ));
            format!(".{verb}({}{})", tool_var(*tool_body), options(pairs))
        }
        Feature::Transform { motion } => match motion {
            RigidMotionDesc::Translate { dx, dy, dz } => format!(
                ".translate({}, {}, {}{})",
                scalar(tree, *dx, context)?,
                scalar(tree, *dy, context)?,
                scalar(tree, *dz, context)?,
                options(vec![label_option(label)])
            ),
            RigidMotionDesc::Rotate { axis: a, angle } => format!(
                ".rotate({}, {}{})",
                axis(spell, a, model.length_unit())?,
                scalar(tree, *angle, context)?,
                options(vec![label_option(label)])
            ),
            _ => return Err(decline("general transforms have no spelling in the skin")),
        },
        other => emit_feature_shaping::call(model, other, label, spell)
            .or_else(|| {
                emit_feature_partition::call(other, label, model.length_unit(), tool_var).map(Ok)
            })
            .ok_or_else(|| decline("this operation has no spelling in the Rhai skin"))??,
    };
    let starts_body = matches!(node.feature, Feature::SeparatePieces { .. });
    Ok(Statement { call, starts_body })
}

#[path = "emit_feature_groups.rs"]
mod emit_feature_groups;
#[path = "emit_feature_partition.rs"]
mod emit_feature_partition;
pub(crate) use emit_feature_partition::{pieces_var, served_body_lines};
#[path = "emit_feature_shaping.rs"]
mod emit_feature_shaping;
