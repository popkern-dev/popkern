//! Pinned faces touching a chart pole: their winding is read by the
//! pole-side witness, which decides only where the boundary runs across
//! the pole's coordinate.

use super::passes;

/// Failed at cfe01f54 (W3 X cells, PK-1307): a ball cutting a rounded
/// block keeps a corner ball's octant whose far rim, the ball's circle,
/// sags toward the corner ball's pole between its two meridians. The
/// pole-side witness read the left step at the station farthest from
/// the pole, on a meridian beside the corner, where it points sideways,
/// and called the honest face dishonest (`winding_singular_witness`:
/// the farthest station whose left step points along v).
#[test]
fn a_corner_ball_octant_whose_rim_sags_toward_its_pole_reads_honest() {
    passes(
        r#"{"cell":{"a":"S","b":"L","config":"X"},"seed":1,"index":10097064,"variant_a":0,"variant_b":1,"b_scale":1.0,"place_b":[[0.9607780322025519,0.060066333052514895,-0.27073531071992857,-0.2058838435090006],[-0.2770043934471846,0.25432105797256227,-0.9266009742508767,0.4546364858287114],[0.01319616792668471,0.9652527312084338,0.260984723780358,-0.2169071960332693],[0.0,0.0,0.0,1.0]],"scene":[[0.8903565832103781,0.2846143225987107,-0.35533060958158097,2.2313634499165103],[0.11349354816929007,0.6170919795431578,0.7786634082242802,1.9889896949568069],[0.44089042772313164,-0.7336158232720883,0.5171300171010479,1.2465417257486413],[0.0,0.0,0.0,1.0]],"scale":1.0,"offset":0.0,"rung":{"offset":0.0,"scale":1.0,"steer_a":"Free","steer_b":"Free"},"aligned":false,"shift":0.0,"contact":null,"curve":[],"curve_closed":false,"third":null}"#,
    );
}

/// Failed at cfe01f54 behind the winding witness (W3 X cells, PK-1308): a
/// ball less a rounded block keeps a sliver of a corner ball at its pole,
/// 4e-3 by 2e-2. The atlas's parity test read the ring's chord to its
/// pole sample as boundary; the reference beside it fell outside the
/// sliver, the far pole's row read as in the face, the atlas charted the
/// complement and declined, and the result could not be measured
/// (`boundary_first_atlas_parity::rows_unfolded`: a pole sample unfolded
/// into its row).
#[test]
fn a_corner_ball_sliver_at_its_pole_is_meshed_on_its_own_side() {
    passes(
        r#"{"cell":{"a":"S","b":"L","config":"X"},"seed":1,"index":4036,"variant_a":2,"variant_b":2,"b_scale":1.0,"place_b":[[0.3087046148558972,0.7956189502880462,0.5212407761382637,-9.063822382094126e-8],[-0.7945744116190105,-0.08551415688868488,0.6011146590891964,7.030229371882854e-8],[0.5228316795747704,-0.5997314523302616,0.6057798444310107,0.6697524392035114],[0.0,0.0,0.0,1.0]],"scene":[[0.19852100433417263,-0.43546742166150654,-0.8780418757152937,-1.8079724872081466],[-0.9721736095677093,0.026190344056750248,-0.23279290955327714,1.4386463932934008],[0.12436994692546355,0.8998234218721298,-0.4181506017598069,2.232673804738128],[0.0,0.0,0.0,1.0]],"scale":1.0,"offset":0.0,"rung":{"offset":0.0,"scale":1.0,"steer_a":{"Pole":0.0},"steer_b":"Free"},"aligned":false,"shift":0.0,"contact":null,"curve":[],"curve_closed":false,"third":null}"#,
    );
}
