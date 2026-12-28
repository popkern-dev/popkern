//! The partition's operations on a script body (design: operations on
//! the cell complex, 5.4): `b.split([t1, t2], keep?)` (the kept pieces,
//! each its own body, `b` first), `b.served_bodies()` (the bodies the
//! latest feature on `b` served),
//! `b.nary_boolean([t1, t2], expr, options?)`,
//! `b.symmetric_difference(t)`, `b.imprint(t)`, `b.keep_pieces(rule)`,
//! `b.separate_pieces(rule)` (returns the new body), with set expressions
//! built by `body(0).and(body(1))`, `at_least(2)`, `exactly_one()`, and
//! piece rules by `all_pieces()`, `inside_tools(expr)`,
//! `containing([x, y, z])`, `largest(n)`.

use popkern_history::feature::{BoolOptions, Fit, NonManifoldPolicy, PieceRule, SetExpr};
use popkern_script::Body;
use popkern_script::prelude::PartitionOp;
use rhai::{Dynamic, Engine, EvalAltResult};

use crate::args::{self, Options};
use crate::body_api::ScriptBody;
use crate::error::{IntoScriptResult, argument_error};

/// The options every boolean takes.
pub(crate) const BOOLEAN_OPTIONS: &[&str] = &["non_manifold", "fit", "label"];
/// The options an imprint takes.
const IMPRINT_OPTIONS: &[&str] = &["fit", "shortest", "label"];
const LABEL_ONLY: &[&str] = &["label"];

/// The tool bodies of a `[t1, t2, ..]` array.
fn tools(argument: &str, value: rhai::Array) -> Result<Vec<Body>, Box<EvalAltResult>> {
    value
        .into_iter()
        .enumerate()
        .map(|(i, v)| {
            v.try_cast::<ScriptBody>()
                .map(|b| b.body)
                .ok_or_else(|| argument_error(argument, format!("item {i} is not a body")))
        })
        .collect()
}

/// A body index, a non-negative integer.
fn index(argument: &str, value: rhai::INT) -> Result<usize, Box<EvalAltResult>> {
    usize::try_from(value)
        .map_err(|_| argument_error(argument, format!("expected a count, got {value}")))
}

/// A non-manifold policy spelled `decline` or `split_to_manifold`.
fn non_manifold(argument: &str, value: &Dynamic) -> Result<NonManifoldPolicy, Box<EvalAltResult>> {
    args::spelling(
        argument,
        value,
        &[
            ("decline", NonManifoldPolicy::Decline),
            ("split_to_manifold", NonManifoldPolicy::SplitToManifold),
            ("general", NonManifoldPolicy::General),
        ],
    )
}

/// How a boolean is asked for: the non-manifold policy, and a looser `fit`
/// as a distance in the document's unit.
pub(crate) fn boolean_options(options: &Options) -> Result<BoolOptions, Box<EvalAltResult>> {
    Ok(BoolOptions {
        non_manifold: options
            .with("non_manifold", non_manifold)?
            .unwrap_or_default(),
        fit: fit(options)?,
    })
}

/// A looser `fit`, a distance in the document's unit.
fn fit(options: &Options) -> Result<Fit, Box<EvalAltResult>> {
    let given = options.with("fit", args::float)?;
    Ok(given.map_or(Fit::Resolution, Fit::Within))
}

/// The options a boolean was asked for with, spelled for its call: those
/// that are not the default.
pub(crate) fn boolean_spelling(
    non_manifold: NonManifoldPolicy,
    fit: Fit,
    unit: popkern_history::unit::Unit,
) -> Vec<(&'static str, String)> {
    let policy = non_manifold_spelling(non_manifold)
        .map(|s| ("non_manifold", crate::emit_spelling::quoted(s)));
    policy.into_iter().chain(fit_spelling(fit, unit)).collect()
}

/// A looser fit spelled for its call.
fn fit_spelling(fit: Fit, unit: popkern_history::unit::Unit) -> Option<(&'static str, String)> {
    match fit {
        Fit::Resolution => None,
        Fit::Within(d) => Some(("fit", length_spelling(d, unit))),
    }
}

/// The distances an imprint was asked for with: those that are not the
/// default.
pub(crate) fn imprint_spelling(
    fit: Fit,
    shortest: Option<f64>,
    unit: popkern_history::unit::Unit,
) -> Vec<(&'static str, String)> {
    let shortest = shortest.map(|d| ("shortest", length_spelling(d, unit)));
    fit_spelling(fit, unit)
        .into_iter()
        .chain(shortest)
        .collect()
}

fn length_spelling(d: f64, unit: popkern_history::unit::Unit) -> String {
    crate::emit_spelling::float(crate::emit_spelling::display_value(unit, d))
}

/// The script spelling of a non-default policy (`None` for the
/// default, which the emitted call leaves out).
fn non_manifold_spelling(policy: NonManifoldPolicy) -> Option<&'static str> {
    match policy {
        NonManifoldPolicy::Decline => None,
        NonManifoldPolicy::SplitToManifold => Some("split_to_manifold"),
        NonManifoldPolicy::General => Some("general"),
    }
}

impl ScriptBody {
    /// Record `op` with the options map's label.
    fn partition(
        &self,
        op: PartitionOp,
        options: &Options,
    ) -> Result<ScriptBody, Box<EvalAltResult>> {
        let body = self
            .body
            .partition_with(&mut self.model.borrow_mut(), op, &options.label()?)
            .script()?;
        Ok(ScriptBody::new(self.model.clone(), body))
    }

    /// The split's kept pieces, each its own body, this body first
    /// (PK-1120).
    fn split_by(
        &self,
        tools: Vec<Body>,
        keep: PieceRule,
        options: &Dynamic,
    ) -> Result<rhai::Array, Box<EvalAltResult>> {
        let options = Options::parse("split", options, LABEL_ONLY)?;
        let body = self.partition(PartitionOp::Split { tools, keep }, &options)?;
        Ok(body.served_all())
    }

    /// The bodies the latest feature on this body served, this body
    /// first: a split's pieces, a split-policy boolean's touching pieces.
    fn served_all(&self) -> rhai::Array {
        let bodies = self.body.served_bodies(&self.model.borrow_mut());
        bodies
            .into_iter()
            .map(|b| Dynamic::from(ScriptBody::new(self.model.clone(), b)))
            .collect()
    }

    fn nary_by(
        &self,
        tools: Vec<Body>,
        expr: SetExpr,
        options: &Dynamic,
    ) -> Result<ScriptBody, Box<EvalAltResult>> {
        let options = Options::parse("nary_boolean", options, BOOLEAN_OPTIONS)?;
        let op = PartitionOp::Nary {
            tools,
            expr,
            options: boolean_options(&options)?,
        };
        self.partition(op, &options)
    }

    fn symmetric_difference_with(
        &self,
        tool: ScriptBody,
        options: &Dynamic,
    ) -> Result<ScriptBody, Box<EvalAltResult>> {
        let options = Options::parse("symmetric_difference", options, LABEL_ONLY)?;
        let op = PartitionOp::Nary {
            tools: vec![tool.body],
            expr: SetExpr::ExactlyOne,
            options: BoolOptions {
                non_manifold: NonManifoldPolicy::SplitToManifold,
                ..BoolOptions::default()
            },
        };
        self.partition(op, &options)
    }

    fn pieces_by(
        &self,
        name: &'static str,
        op: PartitionOp,
        options: &Dynamic,
    ) -> Result<ScriptBody, Box<EvalAltResult>> {
        let options = Options::parse(name, options, LABEL_ONLY)?;
        self.partition(op, &options)
    }

    fn imprint_with(
        &self,
        tool: ScriptBody,
        options: &Dynamic,
    ) -> Result<ScriptBody, Box<EvalAltResult>> {
        let options = Options::parse("imprint", options, IMPRINT_OPTIONS)?;
        let op = PartitionOp::Imprint {
            tool: tool.body,
            fit: fit(&options)?,
            shortest: options.with("shortest", args::float)?,
        };
        self.partition(op, &options)
    }
}

/// Register the set expressions, piece rules and partition operations.
pub fn register(engine: &mut Engine) {
    engine
        .register_type_with_name::<SetExpr>("SetExpr")
        .register_type_with_name::<PieceRule>("PieceRule")
        .register_fn("body", |i: rhai::INT| index("body", i).map(SetExpr::Body))
        .register_fn("any_body", || SetExpr::Any)
        .register_fn("all_bodies", || SetExpr::All)
        .register_fn("exactly_one", || SetExpr::ExactlyOne)
        .register_fn("odd", || SetExpr::Odd)
        .register_fn("at_least", |k: rhai::INT| {
            index("at_least", k).map(SetExpr::AtLeast)
        })
        .register_fn("and", |a: &mut SetExpr, b: SetExpr| {
            SetExpr::And(Box::new(a.clone()), Box::new(b))
        })
        .register_fn("or", |a: &mut SetExpr, b: SetExpr| {
            SetExpr::Or(Box::new(a.clone()), Box::new(b))
        })
        .register_fn("minus", |a: &mut SetExpr, b: SetExpr| {
            SetExpr::Minus(Box::new(a.clone()), Box::new(b))
        })
        .register_fn("all_pieces", || PieceRule::All)
        .register_fn("inside_tools", PieceRule::InsideTools)
        .register_fn("containing", |p: Dynamic| {
            args::vec3("point", &p).map(PieceRule::Containing)
        })
        .register_fn("largest", |n: rhai::INT| {
            index("largest", n).map(PieceRule::Largest)
        })
        .register_fn(
            "split",
            |b: &mut ScriptBody, t: rhai::Array| -> Result<rhai::Array, Box<EvalAltResult>> {
                b.split_by(tools("tools", t)?, PieceRule::All, &Dynamic::UNIT)
            },
        )
        .register_fn(
            "split",
            |b: &mut ScriptBody,
             t: rhai::Array,
             keep: PieceRule|
             -> Result<rhai::Array, Box<EvalAltResult>> {
                b.split_by(tools("tools", t)?, keep, &Dynamic::UNIT)
            },
        )
        .register_fn(
            "split",
            |b: &mut ScriptBody,
             t: rhai::Array,
             keep: PieceRule,
             o: Dynamic|
             -> Result<rhai::Array, Box<EvalAltResult>> {
                b.split_by(tools("tools", t)?, keep, &o)
            },
        )
        .register_fn("served_bodies", |b: &mut ScriptBody| b.served_all())
        .register_fn(
            "nary_boolean",
            |b: &mut ScriptBody,
             t: rhai::Array,
             expr: SetExpr|
             -> Result<ScriptBody, Box<EvalAltResult>> {
                b.nary_by(tools("tools", t)?, expr, &Dynamic::UNIT)
            },
        )
        .register_fn(
            "nary_boolean",
            |b: &mut ScriptBody,
             t: rhai::Array,
             expr: SetExpr,
             o: Dynamic|
             -> Result<ScriptBody, Box<EvalAltResult>> {
                b.nary_by(tools("tools", t)?, expr, &o)
            },
        )
        .register_fn(
            "symmetric_difference",
            |b: &mut ScriptBody, tool: ScriptBody| {
                b.symmetric_difference_with(tool, &Dynamic::UNIT)
            },
        )
        .register_fn(
            "symmetric_difference",
            |b: &mut ScriptBody, tool: ScriptBody, o: Dynamic| {
                b.symmetric_difference_with(tool, &o)
            },
        )
        .register_fn("imprint", |b: &mut ScriptBody, tool: ScriptBody| {
            b.imprint_with(tool, &Dynamic::UNIT)
        })
        .register_fn(
            "imprint",
            |b: &mut ScriptBody, tool: ScriptBody, o: Dynamic| b.imprint_with(tool, &o),
        )
        .register_fn("keep_pieces", |b: &mut ScriptBody, rule: PieceRule| {
            b.pieces_by(
                "keep_pieces",
                PartitionOp::KeepPieces { rule },
                &Dynamic::UNIT,
            )
        })
        .register_fn(
            "keep_pieces",
            |b: &mut ScriptBody, rule: PieceRule, o: Dynamic| {
                b.pieces_by("keep_pieces", PartitionOp::KeepPieces { rule }, &o)
            },
        )
        .register_fn("separate_pieces", |b: &mut ScriptBody, rule: PieceRule| {
            let op = PartitionOp::SeparatePieces { rule };
            b.pieces_by("separate_pieces", op, &Dynamic::UNIT)
        })
        .register_fn(
            "separate_pieces",
            |b: &mut ScriptBody, rule: PieceRule, o: Dynamic| {
                let op = PartitionOp::SeparatePieces { rule };
                b.pieces_by("separate_pieces", op, &o)
            },
        );
}
