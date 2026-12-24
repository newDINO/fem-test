pub use fem_types::mesh::{
    Bounds3, ElemId, Element, ElementKind, HEX_EDGES, HEX_FACES, Mesh, MeshError, Node, NodeId,
    QUAD_EDGES, TET_EDGES, TET_FACES, hex8_shape_derivatives, hex20_shape_derivatives,
    quad4_shape_derivatives, quad8_shape_derivatives, signed_area2, signed_volume6,
    tet10_shape_derivatives, tri6_shape_derivatives,
};
pub use fem_types::result::{
    ElementStress, SolveResult, Stress, StressSample, StressValue, von_mises_stress,
};
