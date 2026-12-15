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
    AnisotropicMaterial, IsotropicMaterial, Material, MaterialExt, MaterialId, PlaneModel,
    SectionExt,
};
pub use mesh::{
    Bounds2, ElemId, Element, ElementKind, Mesh, MeshError, Node, NodeId, signed_area2,
    tri6_shape_derivatives,
};
pub use result::{ElementStress, SolveResult, StressSample, StressValue, von_mises_stress};
pub use solve::solve;
