// Screw drives: every recess a screwdriver fits, cut into a plate, and
// four of them into domed heads. A designation ("PH2", "T25") takes the
// published size; the styles without a published table take their
// dimensions. On a face the recess goes in square to the surface, at the
// face's middle or at the point nearest `at`.
let m = model();

let plate = m.box(60.0, 36.0, 8.0);

let drives = [
    "SL1.2x6.5", "PH2", "PZ2", "H5", "T25",
    "TR25", "SQ2", "TA27", "P6",
    #{ style: "double_hex", size: 5.0 },
    #{ style: "triple_square", size: 4.5 },
    #{ style: "tri_point", size: 5.0 },
    #{ style: "tri_wing", size: 6.0, width: 1.3 },
    #{ style: "torq_set", size: 6.0, width: 1.2 },
    #{ style: "spanner", size: 5.0, width: 1.8 },
];
for i in 0..drives.len() {
    let x = 6.0 + 12.0 * (i % 5);
    let y = 30.0 - 12.0 * (i / 5);
    plate = plate.drive_recess(
        faces().facing("z").at_height(8.0),
        drives[i],
        #{ at: [x, y, 8.0], label: `drive_${i + 1}` });
}

// A domed head: the top of a ball, a drive at its pole.
let heads = ["PH2", "PZ2", "T25", "TR25"];
for i in 0..heads.len() {
    let x = 9.0 + 14.0 * i;
    let head = m.cylinder(5.0, 10.0, #{ at: [x, -12.0, 0.0] });
    head = head.intersect(m.tool(|m| m.sphere(9.0, #{ at: [x, -12.0, -3.0] })));
    head = head.drive_recess(faces().kind("sphere"), heads[i], #{ label: `head_${i + 1}` });
}

m.assert_watertight();
m
