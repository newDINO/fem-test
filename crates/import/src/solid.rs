//! Import a closed STL triangle surface and tetrahedralize it into a `Tet4`
//! finite element mesh.

#[cfg(not(target_family = "wasm"))]
use std::fs::File;
#[cfg(not(target_family = "wasm"))]
use std::path::Path;

use stl_io::IndexedMesh;

use fem_types::Mesh;

use crate::ImportError;
use crate::surface::{SurfaceMesh, SurfaceReport, import_surface_stl_mesh, load_surface_stl_bytes};
use crate::tet::{TetrahedralizationOptions, tetrahedralize_surface_with_options};

#[derive(Clone, Copy, Debug, Default)]
pub struct SolidImportOptions {
    /// Vertex welding tolerance in model units. Defaults to a tolerance based
    /// on the surface bounding-box diagonal.
    pub weld_tolerance: Option<f64>,
}

#[derive(Clone, Debug)]
pub struct SolidImportReport {
    pub source_triangles: usize,
    pub source_vertices: usize,
    pub welded_vertices: usize,
    pub imported_triangles: usize,
    pub skipped_degenerate: usize,
    pub skipped_duplicate: usize,
    pub flipped_triangles: usize,
    pub input_volume: f64,
    pub input_area: f64,
    pub weld_tolerance: f64,
    pub tetrahedra: usize,
    /// True when the generated tetrahedral boundary matches the input surface.
    /// False when exterior tetrahedra were removed from the convex hull
    /// Delaunay mesh, leaving an approximate boundary.
    pub surface_conforming: bool,
    pub removed_exterior_tetrahedra: usize,
    pub interior_points: usize,
    pub mesh_volume: f64,
    pub min_tet_quality: f64,
}

#[cfg(not(target_family = "wasm"))]
pub fn load_stl_solid(
    path: impl AsRef<Path>,
    options: SolidImportOptions,
) -> Result<(Mesh, SolidImportReport), ImportError> {
    let path = path.as_ref();
    let mut file = File::open(path)
        .map_err(|e| ImportError::Stl(format!("cannot open {}: {e}", path.display())))?;
    let stl = stl_io::read_stl(&mut file)
        .map_err(|e| ImportError::Stl(format!("cannot parse {}: {e}", path.display())))?;
    import_stl_solid_mesh(&stl, options)
}

/// Parse an STL solid from memory and tetrahedralize it. This is the entry
/// point used by the web build and by file-dialog/drag-and-drop imports.
pub fn load_stl_solid_bytes(
    bytes: &[u8],
    options: SolidImportOptions,
) -> Result<(Mesh, SolidImportReport), ImportError> {
    load_stl_solid_bytes_with_tetra_options(bytes, options, &TetrahedralizationOptions::default())
}

pub fn load_stl_solid_bytes_with_tetra_options(
    bytes: &[u8],
    options: SolidImportOptions,
    tetra_options: &TetrahedralizationOptions,
) -> Result<(Mesh, SolidImportReport), ImportError> {
    let (surface, surface_report) = load_surface_stl_bytes(bytes, options.weld_tolerance)?;
    finish_import(surface, surface_report, tetra_options)
}

pub fn import_stl_solid_mesh(
    stl: &IndexedMesh,
    options: SolidImportOptions,
) -> Result<(Mesh, SolidImportReport), ImportError> {
    import_stl_solid_mesh_with_tetra_options(stl, options, &TetrahedralizationOptions::default())
}

pub fn import_stl_solid_mesh_with_tetra_options(
    stl: &IndexedMesh,
    options: SolidImportOptions,
    tetra_options: &TetrahedralizationOptions,
) -> Result<(Mesh, SolidImportReport), ImportError> {
    let (surface, surface_report) = import_surface_stl_mesh(stl, options.weld_tolerance)?;
    finish_import(surface, surface_report, tetra_options)
}

fn finish_import(
    surface: SurfaceMesh,
    surface_report: SurfaceReport,
    tetra_options: &TetrahedralizationOptions,
) -> Result<(Mesh, SolidImportReport), ImportError> {
    let result = tetrahedralize_surface_with_options(&surface, tetra_options)?;
    let report = SolidImportReport {
        source_triangles: surface_report.source_triangles,
        source_vertices: surface_report.source_vertices,
        welded_vertices: surface_report.welded_vertices,
        imported_triangles: surface_report.imported_triangles,
        skipped_degenerate: surface_report.skipped_degenerate,
        skipped_duplicate: surface_report.skipped_duplicate,
        flipped_triangles: surface_report.flipped_triangles,
        input_volume: surface_report.volume,
        input_area: surface_report.area,
        weld_tolerance: surface_report.weld_tolerance,
        tetrahedra: result.mesh.elements.len(),
        surface_conforming: result.surface_conforming,
        removed_exterior_tetrahedra: result.removed_exterior_tetrahedra,
        interior_points: result.interior_points,
        mesh_volume: result.volume,
        min_tet_quality: result.min_quality,
    };
    Ok((result.mesh, report))
}
