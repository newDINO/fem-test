pub use fem_types::mesh::{
    Bounds3, ElemId, Element, ElementKind, Mesh, MeshError, Node, NodeId, signed_area2,
    signed_volume6, tri6_shape_derivatives,
};
pub use fem_types::result::{
    ElementStress, SolveResult, Stress, StressSample, StressValue, von_mises_stress,
};
