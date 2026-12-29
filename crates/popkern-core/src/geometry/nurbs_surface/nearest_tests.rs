use super::*;

/// The flat base of a vase of revolution: a disc one knot span from rim to
/// centre, where its chart ends in a pole, the angle in the periodic form
/// (the surface of corpus CR-V 16184).
fn base() -> NurbsSurface {
    let half = std::f64::consts::FRAC_1_SQRT_2;
    let corners = [
        (1.0, 0.0),
        (1.0, 1.0),
        (0.0, 1.0),
        (-1.0, 1.0),
        (-1.0, 0.0),
        (-1.0, -1.0),
        (0.0, -1.0),
        (1.0, -1.0),
        (1.0, 0.0),
        (1.0, 1.0),
    ];
    // Its centre, and the ways to the rim at the start of its angle and a
    // quarter turn on.
    let centre = Point3::new(-1.861512740481913, 1.1505597747544658, -0.8179669728113292);
    let start = Point3::new(-2.501948092713766, 0.8186081016581479, -1.3561589890473726);
    let corner = Point3::new(-3.1223188399099593, 1.000173962279506, -0.729921035646221);
    let (along, across) = (start - centre, corner - start);
    let mut points = Vec::new();
    let mut weights = Vec::new();
    for (i, (a, b)) in corners.into_iter().enumerate() {
        for r in [1.0, 2.0 / 3.0, 1.0 / 3.0, 0.0] {
            points.push(centre + (along * a + across * b) * r);
            weights.push(if i % 2 == 0 { 1.0 } else { half });
        }
    }
    NurbsSurface {
        degree_u: 2,
        degree_v: 3,
        knots_u: vec![
            -0.25, 0.0, 0.0, 0.25, 0.25, 0.5, 0.5, 0.75, 0.75, 1.0, 1.0, 1.25, 1.25,
        ],
        knots_v: vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0],
        control_points: points,
        num_u: 10,
        num_v: 4,
        weights,
    }
}

/// Points just off the disc, a third of its radius out: the seeds alone led to
/// the edge of its chart, 0.27 away.
#[test]
fn a_point_over_a_disc_is_found_on_it() {
    let base = base();
    let field = base.projection_seed_field().expect("a seed field");
    let p = Point3::new(-1.7035697149667581, 1.082878654764388, -1.0263417659085419);
    let off = |(u, v): (f64, f64)| base.point_at(u, v).distance_to(&p);
    let foot = base.closest_point(&p).expect("a foot");
    assert!(off(foot) < 1.0e-7, "found {foot:?}, {} off", off(foot));
    // The control: the seeds alone.
    let alone = crate::geometry::surface::closest_point_from_seed_points(
        &base,
        &p,
        &field.seeds,
        &field.points,
        (false, false),
        6,
    );
    assert!(alone.is_some_and(|f| off(f) > 0.2), "{alone:?}");
}

/// A sheet of four by five spans, humped over and over.
fn humps() -> NurbsSurface {
    let knots = |n: usize| -> Vec<f64> {
        let inner = (0..=n - 3).map(|k| k as f64 / (n - 3) as f64);
        let (first, last) = (std::iter::repeat_n(0.0, 3), std::iter::repeat_n(1.0, 3));
        first.chain(inner).chain(last).collect()
    };
    let (num_u, num_v) = (7, 8);
    let place = |i: usize, j: usize| {
        let (x, y) = (i as f64 / 6.0, j as f64 / 7.0);
        Point3::new(x, y, 0.25 * (7.0 * x).sin() * (9.0 * y + 1.0).cos())
    };
    NurbsSurface {
        degree_u: 3,
        degree_v: 3,
        knots_u: knots(num_u),
        knots_v: knots(num_v),
        control_points: (0..num_u)
            .flat_map(|i| (0..num_v).map(move |j| place(i, j)))
            .collect(),
        num_u,
        num_v,
        weights: vec![1.0; num_u * num_v],
    }
}

/// No point of a fine grid over the surface is nearer than what is found,
/// wherever the point stands; and few walks are needed to say so.
#[test]
fn nothing_on_a_humped_sheet_is_nearer_than_what_is_found() {
    let sheet = humps();
    let field = sheet.projection_seed_field().expect("a seed field");
    let lattice = Lattice::of(&sheet);
    let grid: Vec<Point3> = (0..=200)
        .flat_map(|i| (0..=200).map(move |j| (f64::from(i) / 200.0, f64::from(j) / 200.0)))
        .map(|(u, v)| sheet.point_at(u, v))
        .collect();
    let mut walks = 0;
    for k in 0..150 {
        let part = |step: f64| (step * f64::from(k)).fract();
        let p = Point3::new(part(0.618_034), part(0.414_214), part(0.732_051) - 0.5);
        let foot = sheet.closest_point(&p).expect("a foot");
        let off = sheet.point_at(foot.0, foot.1).distance_to(&p);
        let least = grid.iter().map(|q| q.distance_to(&p));
        let least = least.fold(f64::INFINITY, f64::min);
        // A walk to a far point ends within a thousandth of the way there.
        assert!(off <= 1.001 * least, "{p:?}: {off} found, {least} there");
        let near = vec![true; field.span_boxes.len()];
        walks += sheet.low_places(&lattice, &near, &p, (foot, off)).len();
    }
    assert!(walks < 150, "{walks} walks for 150 points already found");
}

/// How near the cells about a place are said to come at the least is never
/// farther than they come, and close enough to it to save the walks.
#[test]
fn the_cells_about_a_place_come_no_nearer_than_said() {
    for surface in [humps(), base()] {
        let lattice = Lattice::of(&surface);
        let near = vec![true; lattice.spans.len()];
        let [us, vs] = &lattice.stations;
        let (mut tight, mut asked) = (0, 0);
        for k in 0..60 {
            let part = |step: f64| (step * f64::from(k)).fract();
            let (u, v) = (part(0.618_034), part(0.414_214));
            let from = |all: &[f64], x: f64| all[0] + (all[all.len() - 1] - all[0]) * x;
            let on = surface.point_at(from(us, u), from(vs, v));
            let p = on + Vec3::new(0.3, -0.2, 0.4) * part(0.732_051);
            for i in 0..us.len() {
                for j in 0..vs.len() {
                    let said = lattice.clear_by(&surface, &near, (i, j), &p);
                    let ends = |all: &[f64], i: usize| {
                        (all[i.saturating_sub(1)], all[(i + 1).min(all.len() - 1)])
                    };
                    let ((u0, u1), (v0, v1)) = (ends(us, i), ends(vs, j));
                    let share = |a: f64, b: f64, n: usize| a + (b - a) * n as f64 / 12.0;
                    let grid = (0..=12).flat_map(|m| (0..=12).map(move |n| (m, n)));
                    let least = grid
                        .map(|(m, n)| surface.point_at(share(u0, u1, m), share(v0, v1, n)))
                        .map(|q| q.distance_to(&p))
                        .fold(f64::INFINITY, f64::min);
                    assert!(said <= least + 1e-12, "{said} said, {least} there");
                    asked += 1;
                    tight += usize::from(said > 0.8 * least);
                }
            }
        }
        assert!(2 * tight > asked, "{tight} of {asked} close");
    }
}

/// A point close by one part of a sheet lays that part's places and no more.
#[test]
fn only_the_spans_asked_about_are_laid() {
    let sheet = humps();
    let field = sheet.projection_seed_field().expect("a seed field");
    let p = sheet.point_at(0.1, 0.1) + Vec3::new(0.0, 0.0, 0.01);
    let foot = sheet.closest_point(&p).expect("a foot");
    sheet.nearer_in_spans(&p, foot, &field);
    let laid = field
        .lattice
        .get()
        .map_or(0, |l| l.spans.iter().filter(|s| s.get().is_some()).count());
    assert!(laid < field.span_boxes.len() / 2, "{laid} laid");
}
