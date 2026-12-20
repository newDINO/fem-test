pub use fem_types::mesh::{
    Bounds3, ElemId, Element, ElementKind, Mesh, MeshError, Node, NodeId, TET_EDGES, TET_FACES,
    signed_area2, signed_volume6, tet10_shape_derivatives, tri6_shape_derivatives,
};
pub use fem_types::result::{
    ElementStress, SolveResult, Stress, StressSample, StressValue, von_mises_stress,
};
