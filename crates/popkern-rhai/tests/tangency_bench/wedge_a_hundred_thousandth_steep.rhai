// A cube from (-5, -5, -10) to (5, 5, 0) and the half-space above the plane z = y·1e-5: a wedge
// whose deep end stands 1e-4 (ten resolutions, 1e-7 m) under the cube's top.
let m = model();
let cube = m.profile(xy_at(-10.0)).rect(10.0, 10.0).sketch("cube").extrude(blind(10.0));
let n = 1.0 / sqrt(1.0 + 1e-10);
let above = m.tool(|m| m.profile(plane_at([0.0, 0.0, 0.0], [0.0, -1e-5 * n, n])).rect(40.0, 40.0)
    .sketch("above").extrude(blind(20.0)));
cube = cube.intersect(above);
m
