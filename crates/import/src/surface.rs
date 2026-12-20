//! Closed triangle surface cleanup for 3D tetrahedralization.
//!
//! STL stores an unindexed triangle soup. This module welds duplicate vertices,
//! drops degenerate and duplicate facets, repairs consistent winding, and
//! verifies that the result is a single closed, orientable, edge-manifold
//! surface with positive enclosed volume. Anything else is rejected with an
//! explicit error; this is intentionally much stricter than the 2D planar STL
//! importer.

use std::collections::{BTreeMap, HashMap, VecDeque};
use std::io::Cursor;

use stl_io::IndexedMesh;

use fem_types::Bounds3;

use crate::ImportError;

/// A cleaned, outward-oriented closed triangle surface.
#[derive(Clone, Debug)]
pub struct SurfaceMesh {
    pub positions: Vec<[f64; 3]>,
    pub triangles: Vec<[u32; 3]>,
}

impl SurfaceMesh {
    pub fn bounds(&self) -> Option<Bounds3> {
        let first = *self.positions.first()?;
        let mut min = first;
        let mut max = first;
        for position in &self.positions[1..] {
            for axis in 0..3 {
                min[axis] = min[axis].min(position[axis]);
                max[axis] = max[axis].max(position[axis]);
            }
        }
        Some(Bounds3 { min, max })
    }

    /// Total area of the surface triangles.
    pub fn area(&self) -> f64 {
        let mut area = 0.0;
        for &[a, b, c] in &self.triangles {
            let pa = self.positions[a as usize];
            let pb = self.positions[b as usize];
            let pc = self.positions[c as usize];
            area += 0.5 * cross_norm(pa, pb, pc);
        }
        area
    }

    /// Signed enclosed volume using the divergence theorem. Positive for an
    /// outward-oriented closed surface.
    pub fn signed_volume(&self) -> f64 {
        let mut sum = 0.0;
        for &[a, b, c] in &self.triangles {
            let pa = self.positions[a as usize];
            let pb = self.positions[b as usize];
            let pc = self.positions[c as usize];
            sum += dot(pa, cross(pb, pc));
        }
        sum / 6.0
    }
}

#[derive(Clone, Debug)]
pub struct SurfaceReport {
    pub source_triangles: usize,
    pub source_vertices: usize,
    pub welded_vertices: usize,
    pub imported_triangles: usize,
    pub skipped_degenerate: usize,
    pub skipped_duplicate: usize,
    pub flipped_triangles: usize,
    pub volume: f64,
    pub area: f64,
    pub weld_tolerance: f64,
}

/// Parse STL bytes into a cleaned closed surface.
pub fn load_surface_stl_bytes(
    bytes: &[u8],
    weld_tolerance: Option<f64>,
) -> Result<(SurfaceMesh, SurfaceReport), ImportError> {
    let mut cursor = Cursor::new(bytes);
    let stl = stl_io::read_stl(&mut cursor)
        .map_err(|e| ImportError::Stl(format!("cannot parse STL data: {e}")))?;
    import_surface_stl_mesh(&stl, weld_tolerance)
}

/// Clean and validate an STL triangle soup in memory.
pub fn import_surface_stl_mesh(
    stl: &IndexedMesh,
    weld_tolerance: Option<f64>,
) -> Result<(SurfaceMesh, SurfaceReport), ImportError> {
    if stl.faces.is_empty() || stl.vertices.is_empty() {
        return Err(ImportError::EmptyMesh);
    }

    let source_vertices = stl.vertices.len();
    let mut raw_vertices: Vec<[f64; 3]> = Vec::with_capacity(source_vertices);
    let mut min = [f64::INFINITY; 3];
    let mut max = [f64::NEG_INFINITY; 3];
    for vertex in &stl.vertices {
        let p = [vertex.0[0] as f64, vertex.0[1] as f64, vertex.0[2] as f64];
        if !p.iter().all(|value| value.is_finite()) {
            return Err(ImportError::InvalidInput(
                "STL contains a non-finite vertex coordinate".to_owned(),
            ));
        }
        for axis in 0..3 {
            min[axis] = min[axis].min(p[axis]);
            max[axis] = max[axis].max(p[axis]);
        }
        raw_vertices.push(p);
    }

    let diagonal = Bounds3 { min, max }.diagonal();
    if !diagonal.is_finite() || diagonal <= 0.0 {
        return Err(ImportError::EmptyMesh);
    }

    let tolerance = weld_tolerance.unwrap_or_else(|| (diagonal * 1e-6).max(1e-12));
    if !tolerance.is_finite() || tolerance <= 0.0 {
        return Err(ImportError::InvalidInput(
            "weld tolerance must be finite and greater than zero".to_owned(),
        ));
    }

    let area_tolerance = (diagonal * diagonal * 1e-12).max(1e-20);
    let mut positions: Vec<[f64; 3]> = Vec::new();
    let mut weld_map: HashMap<(i64, i64, i64), Vec<u32>> = HashMap::new();
    let mut triangles: Vec<[u32; 3]> = Vec::new();
    let mut seen_faces = HashMap::<[u32; 3], ()>::new();
    let mut skipped_degenerate = 0usize;
    let mut skipped_duplicate = 0usize;

    for face in &stl.faces {
        let mut points = [[0.0f64; 3]; 3];
        for (corner, index) in face.vertices.iter().enumerate() {
            let Some(vertex) = raw_vertices.get(*index) else {
                return Err(ImportError::Stl(
                    "STL face references a missing vertex".to_owned(),
                ));
            };
            points[corner] = *vertex;
        }

        if 0.5 * cross_norm(points[0], points[1], points[2]) <= area_tolerance {
            skipped_degenerate += 1;
            continue;
        }

        let mut ids = [0u32; 3];
        for (corner, p) in points.iter().enumerate() {
            let key = weld_key(*p, tolerance)?;
            let mut chosen = None;
            let mut best_distance_sq = tolerance * tolerance;
            for dz in -1..=1i64 {
                for dy in -1..=1i64 {
                    for dx in -1..=1i64 {
                        let neighbor = (
                            key.0.saturating_add(dx),
                            key.1.saturating_add(dy),
                            key.2.saturating_add(dz),
                        );
                        let Some(candidates) = weld_map.get(&neighbor) else {
                            continue;
                        };
                        for &candidate in candidates {
                            let q = positions[candidate as usize];
                            let d2 = (q[0] - p[0]).powi(2)
                                + (q[1] - p[1]).powi(2)
                                + (q[2] - p[2]).powi(2);
                            if d2 <= best_distance_sq {
                                best_distance_sq = d2;
                                chosen = Some(candidate);
                            }
                        }
                    }
                }
            }

            ids[corner] = match chosen {
                Some(id) => id,
                None => {
                    if positions.len() >= u32::MAX as usize {
                        return Err(ImportError::InvalidInput(
                            "too many vertices for a 32-bit node index".to_owned(),
                        ));
                    }
                    let id = positions.len() as u32;
                    positions.push(*p);
                    weld_map.entry(key).or_default().push(id);
                    id
                }
            };
        }

        if ids[0] == ids[1] || ids[1] == ids[2] || ids[2] == ids[0] {
            skipped_degenerate += 1;
            continue;
        }

        let mut face_key = [ids[0], ids[1], ids[2]];
        face_key.sort_unstable();
        if seen_faces.insert(face_key, ()).is_some() {
            skipped_duplicate += 1;
            continue;
        }

        triangles.push(ids);
    }

    if triangles.is_empty() {
        return Err(ImportError::EmptyMesh);
    }

    let source_triangles = stl.faces.len();
    let welded_vertices = positions.len();
    let imported_triangles = triangles.len();

    // Require a closed edge-manifold surface: every undirected edge is shared
    // by exactly two triangles. Record the two incidences and their directions
    // so inconsistent winding can be repaired below.
    let mut edge_faces: BTreeMap<(u32, u32), Vec<(usize, bool)>> = BTreeMap::new();
    for (face_index, tri) in triangles.iter().enumerate() {
        for corner in 0..3 {
            let a = tri[corner];
            let b = tri[(corner + 1) % 3];
            let key = (a.min(b), a.max(b));
            edge_faces.entry(key).or_default().push((face_index, a < b));
        }
    }

    let mut boundary_edges = 0usize;
    let mut non_manifold_edges = 0usize;
    for incidences in edge_faces.values() {
        match incidences.len() {
            1 => boundary_edges += 1,
            2 => {}
            _ => non_manifold_edges += 1,
        }
    }
    if non_manifold_edges > 0 {
        return Err(ImportError::NonManifoldSurface(format!(
            "found {non_manifold_edges} edge(s) shared by more than two triangles"
        )));
    }
    if boundary_edges > 0 {
        return Err(ImportError::OpenSurface(format!(
            "found {boundary_edges} boundary edge(s); a closed solid surface is required"
        )));
    }

    // Propagate a consistent winding across every shared edge. Two adjacent
    // triangles are consistently oriented when they traverse their shared edge
    // in opposite directions.
    let mut adjacency: Vec<Vec<(usize, bool)>> = vec![Vec::new(); triangles.len()];
    for incidences in edge_faces.values() {
        let (face_a, forward_a) = incidences[0];
        let (face_b, forward_b) = incidences[1];
        let needs_relative_flip = forward_a == forward_b;
        adjacency[face_a].push((face_b, needs_relative_flip));
        adjacency[face_b].push((face_a, needs_relative_flip));
    }

    let mut flip: Vec<Option<bool>> = vec![None; triangles.len()];
    let mut components: Vec<Vec<usize>> = Vec::new();
    for start in 0..triangles.len() {
        if flip[start].is_some() {
            continue;
        }
        flip[start] = Some(false);
        let mut component = Vec::new();
        let mut queue = VecDeque::from([start]);
        while let Some(face) = queue.pop_front() {
            component.push(face);
            let current = flip[face].unwrap_or(false);
            for &(neighbor, relative_flip) in &adjacency[face] {
                let expected = current ^ relative_flip;
                match flip[neighbor] {
                    Some(actual) if actual != expected => {
                        return Err(ImportError::NonOrientableSurface(
                            "surface winding is inconsistent and cannot be oriented".to_owned(),
                        ));
                    }
                    Some(_) => {}
                    None => {
                        flip[neighbor] = Some(expected);
                        queue.push_back(neighbor);
                    }
                }
            }
        }
        components.push(component);
    }

    if components.len() != 1 {
        return Err(ImportError::UnsupportedSurface(format!(
            "found {} disconnected closed shells; this simple Delaunay importer requires exactly one shell",
            components.len()
        )));
    }

    let mut flipped_triangles = 0usize;
    for (face, should_flip) in flip.iter().enumerate() {
        if should_flip.unwrap_or(false) {
            triangles[face].swap(1, 2);
            flipped_triangles += 1;
        }
    }

    let mut surface = SurfaceMesh {
        positions,
        triangles,
    };

    // Orient the single shell outward. A closed surface with negative signed
    // volume has its normals pointing inward.
    let signed_volume = surface.signed_volume();
    let volume_tolerance = diagonal * diagonal * diagonal * 1e-12;
    if !signed_volume.is_finite() || signed_volume.abs() <= volume_tolerance {
        return Err(ImportError::UnsupportedSurface(
            "closed surface encloses zero volume".to_owned(),
        ));
    }
    if signed_volume < 0.0 {
        for tri in &mut surface.triangles {
            tri.swap(1, 2);
        }
        flipped_triangles += surface.triangles.len();
    }

    let volume = surface.signed_volume();
    let area = surface.area();
    if !volume.is_finite() || volume <= 0.0 {
        return Err(ImportError::UnsupportedSurface(
            "closed surface does not enclose a positive volume".to_owned(),
        ));
    }

    let report = SurfaceReport {
        source_triangles,
        source_vertices,
        welded_vertices,
        imported_triangles,
        skipped_degenerate,
        skipped_duplicate,
        flipped_triangles,
        volume,
        area,
        weld_tolerance: tolerance,
    };

    Ok((surface, report))
}

fn weld_key(p: [f64; 3], tolerance: f64) -> Result<(i64, i64, i64), ImportError> {
    fn quantize(value: f64, tolerance: f64) -> Result<i64, ImportError> {
        let q = (value / tolerance).round();
        if !q.is_finite() || q < i64::MIN as f64 || q > i64::MAX as f64 {
            return Err(ImportError::InvalidInput(
                "coordinate is too large for the weld tolerance".to_owned(),
            ));
        }
        Ok(q as i64)
    }
    Ok((
        quantize(p[0], tolerance)?,
        quantize(p[1], tolerance)?,
        quantize(p[2], tolerance)?,
    ))
}

fn cross(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}

fn dot(a: [f64; 3], b: [f64; 3]) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

fn sub(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}

/// Twice the area of triangle `(a, b, c)`.
fn cross_norm(a: [f64; 3], b: [f64; 3], c: [f64; 3]) -> f64 {
    let n = cross(sub(b, a), sub(c, a));
    dot(n, n).sqrt()
}
