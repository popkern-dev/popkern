use super::*;
use crate::geometry::polyhedral_spline::{
    ControlNet, PolyhedralCoverageOptions, build_control_net_surface_complex,
};

/// PK-1443: the components' copy into one body remaps every link,
/// each vertex's outgoing half-edge included. Copied as it stood, it
/// named a half-edge of the source body; the check at the mutation
/// found it at the weld's first edge split.
#[test]
fn assembled_components_keep_their_vertices_outgoing_half_edges() {
    let net = ControlNet::from_obj_str(include_str!(
        "../../../../../docs/code/ACM-ToMS-PnS-1032/1032/Src/testfile/T012.obj"
    ))
    .unwrap();
    let complex =
        build_control_net_surface_complex(&net, PolyhedralCoverageOptions::default()).unwrap();
    let assembled = assemble_components(&complex).unwrap();
    assert!(assembled.brep.validate_vertex_consistency().is_ok());
    assert!(assembled.brep.validate_half_edge_pairing().is_ok());
}
