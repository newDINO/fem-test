//! Mesh importers for the FEM workspace.
//!
//! This crate only depends on `fem-types` (plus the format-specific parser and
//! a small zero-dependency BVH for 3D ray queries), so tools that generate
//! meshes can use it without pulling in the solver's linear algebra stack. The
//! project file format lives in `fem-types::format`.

use fem_types::MeshError;
use thiserror::Error;

pub mod solid;
pub mod stl;
pub mod surface;
pub mod tet;

#[cfg(not(target_family = "wasm"))]
pub use solid::load_stl_solid;
pub use solid::{
    SolidImportOptions, SolidImportReport, import_stl_solid_mesh,
    import_stl_solid_mesh_with_tetra_options, load_stl_solid_bytes,
    load_stl_solid_bytes_with_tetra_options,
};
#[cfg(not(target_family = "wasm"))]
pub use stl::load_stl;
pub use stl::{DropAxis, ImportReport, StlImportOptions, import_stl_mesh, load_stl_bytes};
pub use surface::{SurfaceMesh, SurfaceReport, import_surface_stl_mesh, load_surface_stl_bytes};
pub use tet::{
    Tetrahedralization, TetrahedralizationOptions, tetrahedralize_surface,
    tetrahedralize_surface_with_options, tetrahedralize_surface_with_report,
};

/// How an opened `.stl` file should be interpreted.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Default)]
pub enum StlImportMode {
    /// Planar thin sheet projected to 2D and imported as `Tri3`.
    #[default]
    Plane2D,
    /// Closed 3D surface tetrahedralized into `Tet4`.
    Solid3D,
}

impl StlImportMode {
    pub const fn label(self) -> &'static str {
        match self {
            Self::Plane2D => "2D 平面薄片",
            Self::Solid3D => "3D 封闭实体",
        }
    }
}

#[derive(Debug, Error)]
pub enum ImportError {
    #[error("STL import failed: {0}")]
    Stl(String),
    #[error("mesh is empty")]
    EmptyMesh,
    #[error("mesh is not a single axis-aligned plane: {0}")]
    NonPlanar(String),
    #[error("invalid input: {0}")]
    InvalidInput(String),
    #[error("surface is not closed: {0}")]
    OpenSurface(String),
    #[error("surface is not a manifold triangle mesh: {0}")]
    NonManifoldSurface(String),
    #[error("surface cannot be consistently oriented: {0}")]
    NonOrientableSurface(String),
    #[error("unsupported surface: {0}")]
    UnsupportedSurface(String),
    #[error("tetrahedralization failed: {0}")]
    Tetrahedralization(String),
    #[error(transparent)]
    Mesh(#[from] MeshError),
}
