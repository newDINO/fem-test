pub mod assemble;
pub mod bc;
pub mod constraints;
pub mod dof;
pub mod element;
pub mod error;
pub mod material;
pub mod mesh;
pub mod result;
pub mod solve;

pub use bc::{BoundaryConditions, Constraint};
pub use constraints::{DofRelations, resolve as resolve_constraints};
pub use dof::{DofId, DofMap};
pub use error::FemError;
pub use fem_types;
pub use fem_types::model::Model;
pub use fem_types::section::{Section, SectionAssignment, SectionAssignmentError, SectionId};
pub use material::{
    Analysis, AnisotropicMaterial, IsotropicMaterial, Material, MaterialExt, MaterialId,
    PlaneModel, SectionExt,
};
pub use mesh::{
    Bounds3, ElemId, Element, ElementKind, HEX_EDGES, HEX_FACES, Mesh, MeshError, Node, NodeId,
    QUAD_EDGES, Stress, TET_EDGES, TET_FACES, hex8_shape_derivatives, hex20_shape_derivatives,
    quad4_shape_derivatives, quad8_shape_derivatives, signed_area2, signed_volume6,
    tet10_shape_derivatives, tri6_shape_derivatives,
};
pub use result::{ElementStress, SolveResult, StressSample, StressValue, von_mises_stress};
pub use solve::solve;
