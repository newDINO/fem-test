//! Shared, dependency-light data types for the FEM file format.
//!
//! This crate deliberately does not depend on the solver's linear algebra
//! stack (`faer`, `nalgebra`). External tools that only generate meshes or read
//! results can depend on `fem-types` alone.
//!
//! The on-disk format lives in [`format`] and is enabled by default. It uses
//! MessagePack (via `rmp-serde`) with named struct fields.

pub mod material;
pub mod mesh;
pub mod model;
pub mod result;
pub mod section;

#[cfg(feature = "format")]
pub mod format;

pub use material::{IsotropicMaterial, Material, MaterialId};
pub use mesh::{
    Bounds3, ElemId, Element, ElementKind, Mesh, MeshError, Node, NodeId, TET_EDGES, TET_FACES,
    signed_area2, signed_volume6, tet10_shape_derivatives,
};
pub use model::{Analysis, Model, PlaneModel};
pub use result::{ElementStress, SolveResult, Stress, StressSample, StressValue, von_mises_stress};
pub use section::{Section, SectionAssignment, SectionAssignmentError, SectionId};
