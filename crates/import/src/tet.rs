//! A deliberately small incremental (Bowyer-Watson) Delaunay
//! tetrahedralizer for closed triangle surfaces.
//!
//! This is an *unconstrained* Delaunay triangulation of the surface vertices.
//! It does not insert Steiner points and does not perform constrained boundary
//! recovery. If the Delaunay boundary already matches the input surface, that
//! conforming mesh is returned. Otherwise (for example a concave shape such as
//! the Stanford bunny) tetrahedra whose centroid lies outside the input solid
//! are removed, as suggested in Matthias Müller's "Writing a Tetrahedralizer
//! for Blender": the remaining interior tetrahedra form a valid closed Tet4
//! mesh, but its outer boundary can be a rough approximation rather than the
//! original input triangles. This non-conforming fallback is marked in the
//! result/report. Open shells, non-manifold or non-orientable surfaces,
//! multiple shells/cavities, degenerate/cospherical cases that perturb into an
//! unusable triangulation, and numerical failures still return an explicit
//! [`ImportError`] instead of producing an invalid mesh.

use std::collections::BTreeMap;

use dbvh::{BoundingVolume, Bvh, RayCast, Vector};
use fem_types::{Element, Mesh, Node, NodeId, TET_FACES, signed_volume6};

use crate::ImportError;
use crate::surface::SurfaceMesh;

const PERTURBATION: f64 = 1e-9;

/// Additional controls for the incremental Delaunay tetrahedralizer.
#[derive(Clone, Copy, Debug, Default)]
pub struct TetrahedralizationOptions {
    /// Sample a regular grid with this resolution along the longest bounding
    /// box dimension and insert grid points that lie inside the solid as
    /// interior Steiner points. `0` only uses surface vertices.
    pub interior_resolution: usize,
    /// If greater than zero, reject the result when its minimum normalized
    /// tetrahedron shape quality is below this threshold. `0` disables the
    /// check. A regular tetrahedron has quality `1`.
    pub min_quality: f64,
}

/// Result of tetrahedralizing a cleaned closed surface.
#[derive(Clone, Debug)]
pub struct Tetrahedralization {
    pub mesh: Mesh,
    /// True when the tetrahedral mesh boundary matches the input surface
    /// geometrically. False when exterior tetrahedra were removed and the
    /// boundary is only an approximation.
    pub surface_conforming: bool,
    /// Number of Delaunay tetrahedra removed because their centroid was
    /// outside the input solid.
    pub removed_exterior_tetrahedra: usize,
    /// Number of interior grid points inserted by the sampling step.
    pub interior_points: usize,
    /// Total volume of the returned tetrahedra.
    pub volume: f64,
    /// Minimum normalized tetrahedron shape quality (1.0 for a regular
    /// tetrahedron).
    pub min_quality: f64,
}

/// Tetrahedralize a cleaned closed surface into linear `Tet4` elements.
pub fn tetrahedralize_surface(surface: &SurfaceMesh) -> Result<Mesh, ImportError> {
    Ok(tetrahedralize_surface_with_report(surface)?.mesh)
}

/// Tetrahedralize a surface and return whether the result conforms exactly to
/// the input boundary.
pub fn tetrahedralize_surface_with_report(
    surface: &SurfaceMesh,
) -> Result<Tetrahedralization, ImportError> {
    tetrahedralize_surface_with_options(surface, &TetrahedralizationOptions::default())
}

/// Tetrahedralize a surface with explicit interior sampling options.
pub fn tetrahedralize_surface_with_options(
    surface: &SurfaceMesh,
    options: &TetrahedralizationOptions,
) -> Result<Tetrahedralization, ImportError> {
    if !options.min_quality.is_finite() || options.min_quality < 0.0 {
        return Err(ImportError::InvalidInput(
            "minimum tetrahedron quality must be finite and non-negative".to_owned(),
        ));
    }
    let surface_vertex_count = surface.positions.len();
    if surface_vertex_count < 4 {
        return Err(ImportError::Tetrahedralization(format!(
            "at least 4 surface vertices are required, found {surface_vertex_count}"
        )));
    }

    let bounds = surface
        .bounds()
        .ok_or_else(|| ImportError::Tetrahedralization("surface has no vertices".to_owned()))?;
    let scale = bounds
        .size()
        .into_iter()
        .fold(0.0_f64, |acc, value| acc.max(value.abs()));
    if !scale.is_finite() || scale <= 0.0 {
        return Err(ImportError::Tetrahedralization(
            "surface bounding box has zero size".to_owned(),
        ));
    }
    let center = bounds.center();
    let diagonal = bounds.diagonal().max(1e-12);

    if options.interior_resolution > 100 {
        return Err(ImportError::InvalidInput(
            "interior resolution must be at most 100".to_owned(),
        ));
    }
    let mut surface_index = None;
    let interior_positions = if options.interior_resolution > 0 {
        let index = SurfaceIndex::new(surface);
        let points = sample_interior_points(surface, &index, options.interior_resolution, diagonal);
        surface_index = Some(index);
        points
    } else {
        Vec::new()
    };
    let mut all_positions = surface.positions.clone();
    let interior_points = interior_positions.len();
    all_positions.extend(interior_positions);

    // Normalize and apply a deterministic, very small perturbation to break
    // cospherical degeneracies (for example the eight vertices of a cube).
    // The output mesh always uses the original, unperturbed coordinates.
    let mut coords: Vec<[f64; 3]> = all_positions
        .iter()
        .enumerate()
        .map(|(index, p)| perturbed_point(index, *p, center, scale))
        .collect();
    let n = all_positions.len();

    // A large tetrahedron that strictly contains the normalized surface box
    // [-0.5, 0.5]^3. The four extra vertices are removed at the end.
    const SUPER: f64 = 4.0;
    coords.push([-SUPER, -SUPER, -SUPER]);
    coords.push([3.0 * SUPER, -SUPER, -SUPER]);
    coords.push([-SUPER, 3.0 * SUPER, -SUPER]);
    coords.push([-SUPER, -SUPER, 3.0 * SUPER]);
    let super_tet = [n, n + 1, n + 2, n + 3];
    if signed_volume6(
        coords[super_tet[0]],
        coords[super_tet[1]],
        coords[super_tet[2]],
        coords[super_tet[3]],
    ) <= 0.0
    {
        return Err(ImportError::Tetrahedralization(
            "internal error: super tetrahedron is inverted".to_owned(),
        ));
    }

    let mut tets: Vec<[usize; 4]> = vec![super_tet];

    for point in 0..n {
        let mut bad_tets = Vec::new();
        for (index, tet) in tets.iter().enumerate() {
            if insphere(&coords, *tet, point) > 0.0 {
                bad_tets.push(index);
            }
        }
        if bad_tets.is_empty() {
            return Err(ImportError::Tetrahedralization(format!(
                "incremental Delaunay failed while inserting vertex {point}: \
                 no tetrahedron circumsphere contains the point"
            )));
        }

        let mut is_bad = vec![false; tets.len()];
        for &index in &bad_tets {
            is_bad[index] = true;
        }

        // Collect the boundary faces of the polyhedral cavity. Faces shared by
        // two bad tetrahedra cancel; each remaining face is oriented outward
        // from the bad region.
        let mut cavity_faces: BTreeMap<[usize; 3], ([usize; 3], usize)> = BTreeMap::new();
        for &index in &bad_tets {
            let tet = tets[index];
            for template in TET_FACES {
                let face = [tet[template[0]], tet[template[1]], tet[template[2]]];
                let key = sorted_usize(face);
                cavity_faces
                    .entry(key)
                    .and_modify(|entry| entry.1 += 1)
                    .or_insert((face, 1));
            }
        }

        let mut next_tets: Vec<[usize; 4]> = tets
            .iter()
            .enumerate()
            .filter(|(index, _)| !is_bad[*index])
            .map(|(_, tet)| *tet)
            .collect();

        for (_, (face, count)) in cavity_faces {
            match count {
                1 => {
                    let new_tet = [point, face[0], face[1], face[2]];
                    let volume6 = signed_volume6(
                        coords[new_tet[0]],
                        coords[new_tet[1]],
                        coords[new_tet[2]],
                        coords[new_tet[3]],
                    );
                    if !volume6.is_finite() || volume6 <= 0.0 {
                        return Err(ImportError::Tetrahedralization(format!(
                            "incremental Delaunay produced a degenerate cavity face \
                             while inserting vertex {point}"
                        )));
                    }
                    next_tets.push(new_tet);
                }
                2 => {}
                other => {
                    return Err(ImportError::Tetrahedralization(format!(
                        "internal error: cavity face shared by {other} tetrahedra \
                         while inserting vertex {point}"
                    )));
                }
            }
        }

        tets = next_tets;
    }

    // Remove tetrahedra touching the artificial super vertices and re-orient
    // them using the original, unperturbed coordinates.
    let volume_tolerance = diagonal * diagonal * diagonal * 1e-12;
    let mut elements = Vec::new();
    for tet in tets {
        if tet.iter().any(|&vertex| vertex >= n) {
            continue;
        }
        let mut ordered = tet;
        let volume6 = signed_volume6(
            all_positions[ordered[0]],
            all_positions[ordered[1]],
            all_positions[ordered[2]],
            all_positions[ordered[3]],
        );
        if !volume6.is_finite() {
            return Err(ImportError::Tetrahedralization(
                "tetrahedralization produced a non-finite element volume".to_owned(),
            ));
        }
        if volume6 < 0.0 {
            ordered.swap(1, 2);
        }
        let volume6 = signed_volume6(
            all_positions[ordered[0]],
            all_positions[ordered[1]],
            all_positions[ordered[2]],
            all_positions[ordered[3]],
        );
        if volume6.abs() <= volume_tolerance {
            // The artificial perturbation can create flat sliver tetrahedra
            // whose vertices were coplanar in the original geometry (for
            // example four vertices of a box face). They have zero volume in
            // the real coordinates, so drop them; the conformity check below
            // verifies that the remaining interior tetrahedra still cover the
            // whole input solid.
            continue;
        }
        elements.push(Element::Tet4([
            NodeId(ordered[0] as u32),
            NodeId(ordered[1] as u32),
            NodeId(ordered[2] as u32),
            NodeId(ordered[3] as u32),
        ]));
    }

    if elements.is_empty() {
        return Err(ImportError::Tetrahedralization(
            "all generated tetrahedra touched the artificial super tetrahedron".to_owned(),
        ));
    }

    let nodes = all_positions
        .iter()
        .map(|position| Node {
            position: *position,
        })
        .collect();
    let candidate = Mesh { nodes, elements };
    candidate.validate()?;
    let boundary_faces = boundary_faces_and_verify_topology(&candidate)?;
    let candidate_volume = mesh_volume(&candidate);

    if verify_surface_conformity(surface, &candidate, &boundary_faces, diagonal).is_ok() {
        let min_quality = minimum_quality(&candidate);
        check_min_quality(min_quality, options.min_quality)?;
        return Ok(Tetrahedralization {
            mesh: candidate,
            surface_conforming: true,
            removed_exterior_tetrahedra: 0,
            interior_points,
            volume: candidate_volume,
            min_quality,
        });
    }

    // Concave inputs: an unconstrained Delaunay triangulation fills the convex
    // hull, so part of it lies outside the input solid. Keep only tetrahedra
    // whose centroid is inside the input closed surface, as in Müller's
    // "Writing a Tetrahedralizer for Blender". The resulting boundary may not
    // coincide with the input triangles, but the tetrahedral mesh itself is
    // still a valid closed Tet4 mesh.
    let fallback_index;
    let surface_index = match &surface_index {
        Some(index) => index,
        None => {
            fallback_index = SurfaceIndex::new(surface);
            &fallback_index
        }
    };
    let mut kept_elements = Vec::new();
    let mut removed_exterior_tetrahedra = 0usize;
    for element in &candidate.elements {
        let Element::Tet4(tet) = *element else {
            continue;
        };
        let [a, b, c, d] = candidate.node_coords(&tet);
        let centroid = [
            (a[0] + b[0] + c[0] + d[0]) * 0.25,
            (a[1] + b[1] + c[1] + d[1]) * 0.25,
            (a[2] + b[2] + c[2] + d[2]) * 0.25,
        ];
        if point_inside_surface(centroid, surface_index, diagonal) {
            kept_elements.push(*element);
        } else {
            removed_exterior_tetrahedra += 1;
        }
    }

    if kept_elements.is_empty() {
        return Err(ImportError::Tetrahedralization(
            "Delaunay tetrahedralization produced no tetrahedra inside the input solid".to_owned(),
        ));
    }
    if removed_exterior_tetrahedra == 0 {
        // Filtering changed nothing, so report the original conformity error
        // instead of accepting the same non-conforming candidate.
        verify_surface_conformity(surface, &candidate, &boundary_faces, diagonal)?;
    }

    let filtered = compact_mesh(&all_positions, &kept_elements);
    filtered.validate()?;
    let filtered_boundary = boundary_faces_and_verify_topology(&filtered)?;
    let volume = mesh_volume(&filtered);
    if !volume.is_finite() || volume <= 0.0 {
        return Err(ImportError::Tetrahedralization(
            "interior tetrahedralization has an invalid total volume".to_owned(),
        ));
    }
    let surface_conforming =
        verify_surface_conformity(surface, &filtered, &filtered_boundary, diagonal).is_ok();
    let min_quality = minimum_quality(&filtered);
    check_min_quality(min_quality, options.min_quality)?;

    Ok(Tetrahedralization {
        mesh: filtered,
        surface_conforming,
        removed_exterior_tetrahedra,
        interior_points,
        volume,
        min_quality,
    })
}

fn check_min_quality(min_quality: f64, threshold: f64) -> Result<(), ImportError> {
    if threshold > 0.0 && min_quality < threshold {
        return Err(ImportError::Tetrahedralization(format!(
            "minimum tetrahedron shape quality {min_quality:.3e} is below the \
             requested threshold {threshold:.3e}"
        )));
    }
    Ok(())
}

/// Sample a deterministic jittered grid inside the solid. Points too close to
/// the surface are discarded, mirroring the "Interior resolution" option of
/// Müller's Blender plugin.
fn sample_interior_points(
    surface: &SurfaceMesh,
    surface_index: &SurfaceIndex,
    resolution: usize,
    diagonal: f64,
) -> Vec<[f64; 3]> {
    if resolution == 0 {
        return Vec::new();
    }
    let Some(bounds) = surface.bounds() else {
        return Vec::new();
    };
    let size = bounds.size();
    let dimension = size
        .into_iter()
        .fold(0.0_f64, |acc, value| acc.max(value.abs()));
    if !dimension.is_finite() || dimension <= 0.0 {
        return Vec::new();
    }
    let spacing = dimension / resolution as f64;
    if !spacing.is_finite() || spacing <= 0.0 {
        return Vec::new();
    }
    let min_clearance = 0.5 * spacing;
    let min_clearance_sq = min_clearance * min_clearance;
    let jitter_amplitude = 0.005 * spacing;
    let counts = [
        (size[0] / spacing).floor() as usize + 1,
        (size[1] / spacing).floor() as usize + 1,
        (size[2] / spacing).floor() as usize + 1,
    ];

    let mut points = Vec::new();
    for ix in 0..counts[0] {
        for iy in 0..counts[1] {
            for iz in 0..counts[2] {
                let seed = ((ix as u64).wrapping_mul(73856093))
                    ^ ((iy as u64).wrapping_mul(19349663))
                    ^ ((iz as u64).wrapping_mul(83492791));
                let jitter = |offset: u64| -> f64 {
                    let value = splitmix64(seed.wrapping_add(offset));
                    ((value >> 11) as f64 / (1u64 << 53) as f64 - 0.5) * 2.0 * jitter_amplitude
                };
                let point = [
                    bounds.min[0] + ix as f64 * spacing + jitter(0),
                    bounds.min[1] + iy as f64 * spacing + jitter(1),
                    bounds.min[2] + iz as f64 * spacing + jitter(2),
                ];
                if !point_inside_surface(point, surface_index, diagonal) {
                    continue;
                }
                if distance_sq_to_surface(point, surface) <= min_clearance_sq {
                    continue;
                }
                points.push(point);
            }
        }
    }
    points
}

fn minimum_quality(mesh: &Mesh) -> f64 {
    mesh.elements
        .iter()
        .filter_map(|element| {
            let Element::Tet4(tet) = *element else {
                return None;
            };
            let [a, b, c, d] = mesh.node_coords(&tet);
            Some(tet_quality(a, b, c, d))
        })
        .fold(f64::INFINITY, f64::min)
        .min(1.0) // an empty mesh and any numerical overshoot are reported sanely
}

/// Normalized tetrahedron shape quality used by Müller's Blender plugin:
/// `12/sqrt(2) * volume / rms(edge lengths)^3`; 1.0 for a regular tetrahedron,
/// approaching 0.0 for flat slivers.
fn tet_quality(a: [f64; 3], b: [f64; 3], c: [f64; 3], d: [f64; 3]) -> f64 {
    let edges = [
        sub(b, a),
        sub(c, a),
        sub(d, a),
        sub(c, b),
        sub(d, c),
        sub(b, d),
    ];
    let mean_square = edges.iter().map(|edge| dot(*edge, *edge)).sum::<f64>() / 6.0;
    if !mean_square.is_finite() || mean_square <= 0.0 {
        return 0.0;
    }
    let rms = mean_square.sqrt();
    let volume = signed_volume6(a, b, c, d) / 6.0;
    let quality = 12.0 / 2.0_f64.sqrt() * volume.abs() / (rms * rms * rms);
    if quality.is_finite() {
        quality.clamp(0.0, 1.0)
    } else {
        0.0
    }
}

/// Remove unused vertices after exterior tetrahedra have been discarded.
fn compact_mesh(positions: &[[f64; 3]], elements: &[Element]) -> Mesh {
    let mut used = vec![false; positions.len()];
    for element in elements {
        for node in element.nodes() {
            if let Some(flag) = used.get_mut(node.index()) {
                *flag = true;
            }
        }
    }
    let mut remap = vec![u32::MAX; positions.len()];
    let mut nodes = Vec::new();
    for (index, position) in positions.iter().enumerate() {
        if used[index] {
            remap[index] = nodes.len() as u32;
            nodes.push(Node {
                position: *position,
            });
        }
    }
    let mut remapped = Vec::with_capacity(elements.len());
    for element in elements {
        let Element::Tet4(tet) = *element else {
            continue;
        };
        remapped.push(Element::Tet4([
            NodeId(remap[tet[0].index()]),
            NodeId(remap[tet[1].index()]),
            NodeId(remap[tet[2].index()]),
            NodeId(remap[tet[3].index()]),
        ]));
    }
    Mesh {
        nodes,
        elements: remapped,
    }
}

fn mesh_volume(mesh: &Mesh) -> f64 {
    mesh.elements
        .iter()
        .map(|element| {
            let Element::Tet4(tet) = *element else {
                return 0.0;
            };
            let [a, b, c, d] = mesh.node_coords(&tet);
            signed_volume6(a, b, c, d) / 6.0
        })
        .sum()
}

/// Verify that faces are manifold and consistently oriented, and return the
/// boundary triangles oriented outward.
fn boundary_faces_and_verify_topology(mesh: &Mesh) -> Result<Vec<[u32; 3]>, ImportError> {
    let mut face_map: BTreeMap<[u32; 3], (Option<[u32; 3]>, usize)> = BTreeMap::new();
    for element in &mesh.elements {
        let Element::Tet4(tet) = *element else {
            return Err(ImportError::Tetrahedralization(
                "internal error: expected only Tet4 elements".to_owned(),
            ));
        };
        for template in TET_FACES {
            let face = [tet[template[0]].0, tet[template[1]].0, tet[template[2]].0];
            let key = sorted_u32(face);
            if let Some(entry) = face_map.get_mut(&key) {
                if entry.1 == 2 {
                    return Err(ImportError::Tetrahedralization(format!(
                        "tetrahedralization produced a non-manifold face shared by \
                         more than two tetrahedra (nodes {},{},{})",
                        key[0], key[1], key[2]
                    )));
                }
                if let Some(previous) = entry.0
                    && face_parity(previous) == face_parity(face)
                {
                    return Err(ImportError::Tetrahedralization(
                        "tetrahedralization has two adjacent tetrahedra with \
                         the same face orientation"
                            .to_owned(),
                    ));
                }
                entry.0 = None;
                entry.1 += 1;
            } else {
                face_map.insert(key, (Some(face), 1));
            }
        }
    }

    let mut boundary_faces = Vec::new();
    for (_, (oriented, count)) in face_map {
        if count == 1
            && let Some(face) = oriented
        {
            boundary_faces.push(face);
        }
    }
    if boundary_faces.is_empty() {
        return Err(ImportError::Tetrahedralization(
            "tetrahedralization has no boundary surface".to_owned(),
        ));
    }
    Ok(boundary_faces)
}

/// Validate that the tetrahedral mesh boundary represents the same closed
/// surface as the input and that its volume is conserved.
fn verify_surface_conformity(
    surface: &SurfaceMesh,
    mesh: &Mesh,
    boundary_faces: &[[u32; 3]],
    diagonal: f64,
) -> Result<(), ImportError> {
    let mesh_positions: Vec<[f64; 3]> = mesh.nodes.iter().map(|node| node.position).collect();
    let surface_area = surface.area();
    let boundary_area: f64 = boundary_faces
        .iter()
        .map(|&[a, b, c]| {
            0.5 * cross_norm(
                mesh_positions[a as usize],
                mesh_positions[b as usize],
                mesh_positions[c as usize],
            )
        })
        .sum();
    let area_tolerance = (surface_area.abs() * 1e-7).max(diagonal * diagonal * 1e-12);
    if (boundary_area - surface_area).abs() > area_tolerance {
        return Err(ImportError::Tetrahedralization(format!(
            "Delaunay tetrahedralization does not conform to the input surface: \
             boundary area {boundary_area:.6e} differs from input area {surface_area:.6e}"
        )));
    }

    let input_volume = surface.signed_volume().abs();
    let mesh_volume = mesh_volume(mesh);
    let volume_tolerance = (input_volume * 1e-7).max(diagonal * diagonal * diagonal * 1e-12);
    if (mesh_volume - input_volume).abs() > volume_tolerance {
        return Err(ImportError::Tetrahedralization(format!(
            "Delaunay tetrahedralization does not fill the input solid: \
             mesh volume {mesh_volume:.6e} differs from surface volume {input_volume:.6e}"
        )));
    }

    // Empty sphere Delaunay triangulates the convex hull of the surface
    // vertices. Verify that both surfaces represent the same geometry; this
    // accepts retriangulated coplanar patches but rejects concave solids whose
    // convex hull adds faces that are not on the input surface.
    let distance_tolerance = diagonal * 1e-7;
    let barycentric_tolerance = 1e-7;

    for &face in boundary_faces {
        let [a, b, c] = face.map(|node| mesh_positions[node as usize]);
        for sample in triangle_samples(a, b, c) {
            if !point_on_triangles(
                sample,
                &surface.positions,
                &surface.triangles,
                distance_tolerance,
                barycentric_tolerance,
            ) {
                return Err(ImportError::Tetrahedralization(format!(
                    "Delaunay tetrahedralization does not conform to the input surface: \
                     generated boundary face is not covered by the input triangles \
                     (sample at [{:.6e}, {:.6e}, {:.6e}])",
                    sample[0], sample[1], sample[2]
                )));
            }
        }
    }

    for &triangle in &surface.triangles {
        let [a, b, c] = triangle.map(|node| surface.positions[node as usize]);
        for sample in triangle_samples(a, b, c) {
            if !point_on_triangles(
                sample,
                &mesh_positions,
                boundary_faces,
                distance_tolerance,
                barycentric_tolerance,
            ) {
                return Err(ImportError::Tetrahedralization(format!(
                    "Delaunay tetrahedralization does not conform to the input surface: \
                     input triangle region is missing from the generated boundary \
                     (sample at [{:.6e}, {:.6e}, {:.6e}])",
                    sample[0], sample[1], sample[2]
                )));
            }
        }
    }

    Ok(())
}

#[derive(Clone, Copy)]
struct CachedTriangle {
    a: [f64; 3],
    edge1: [f64; 3],
    edge2: [f64; 3],
    normal: [f64; 3],
}

#[derive(Clone, Copy, Debug)]
struct BvhPoint([f64; 3]);

impl Vector for BvhPoint {
    fn distance_heuristic(&self, other: &Self) -> f32 {
        dot(sub(self.0, other.0), sub(self.0, other.0)) as f32
    }
}

#[derive(Clone, Copy, Debug)]
struct Aabb {
    min: [f64; 3],
    max: [f64; 3],
}

impl Aabb {
    fn from_triangle(a: [f64; 3], b: [f64; 3], c: [f64; 3]) -> Self {
        Self {
            min: [
                a[0].min(b[0]).min(c[0]),
                a[1].min(b[1]).min(c[1]),
                a[2].min(b[2]).min(c[2]),
            ],
            max: [
                a[0].max(b[0]).max(c[0]),
                a[1].max(b[1]).max(c[1]),
                a[2].max(b[2]).max(c[2]),
            ],
        }
    }
}

impl BoundingVolume for Aabb {
    type Point = BvhPoint;

    fn union(&self, other: &Self) -> Self {
        Self {
            min: [
                self.min[0].min(other.min[0]),
                self.min[1].min(other.min[1]),
                self.min[2].min(other.min[2]),
            ],
            max: [
                self.max[0].max(other.max[0]),
                self.max[1].max(other.max[1]),
                self.max[2].max(other.max[2]),
            ],
        }
    }

    fn surface_area_heuristic(&self) -> f32 {
        let size = [
            self.max[0] - self.min[0],
            self.max[1] - self.min[1],
            self.max[2] - self.min[2],
        ];
        (size[0] * size[1] + size[0] * size[2] + size[1] * size[2]) as f32
    }

    fn center(&self) -> Self::Point {
        BvhPoint([
            0.5 * (self.min[0] + self.max[0]),
            0.5 * (self.min[1] + self.max[1]),
            0.5 * (self.min[2] + self.max[2]),
        ])
    }

    fn contains(&self, other: &Self) -> bool {
        (0..3).all(|axis| self.min[axis] <= other.min[axis] && self.max[axis] >= other.max[axis])
    }
}

impl RayCast for Aabb {
    type Vector = BvhPoint;

    fn ray_cast(&self, origin: &Self::Vector, direction: &Self::Vector) -> Option<f32> {
        let mut t_min = 0.0_f64;
        let mut t_max = f64::INFINITY;
        for axis in 0..3 {
            let dir = direction.0[axis];
            let origin = origin.0[axis];
            if dir.abs() < 1e-30 {
                if origin < self.min[axis] || origin > self.max[axis] {
                    return None;
                }
                continue;
            }
            let inv = 1.0 / dir;
            let mut t_near = (self.min[axis] - origin) * inv;
            let mut t_far = (self.max[axis] - origin) * inv;
            if t_near > t_far {
                std::mem::swap(&mut t_near, &mut t_far);
            }
            t_min = t_min.max(t_near);
            t_max = t_max.min(t_far);
            if t_min > t_max {
                return None;
            }
        }
        Some(t_min.min(f32::MAX as f64) as f32)
    }
}

/// Static triangle BVH built with `dbvh`; used for the repeated point-in-solid
/// and ray queries during exterior filtering and interior sampling.
struct SurfaceIndex {
    triangles: Vec<CachedTriangle>,
    bvh: Bvh<Aabb, u32>,
}

impl SurfaceIndex {
    fn new(surface: &SurfaceMesh) -> Self {
        let mut triangles = Vec::with_capacity(surface.triangles.len());
        let mut bvh: Bvh<Aabb, u32> = Bvh::new();
        for (index, &[ia, ib, ic]) in surface.triangles.iter().enumerate() {
            let a = surface.positions[ia as usize];
            let b = surface.positions[ib as usize];
            let c = surface.positions[ic as usize];
            let edge1 = sub(b, a);
            let edge2 = sub(c, a);
            let normal = cross(edge1, edge2);
            bvh.insert_leaf(Aabb::from_triangle(a, b, c), index as u32);
            triangles.push(CachedTriangle {
                a,
                edge1,
                edge2,
                normal,
            });
        }
        Self { triangles, bvh }
    }
}

/// Point-in-solid test against a closed outward-oriented triangle surface.
///
/// A few generic rays are cast in different directions; each ray looks at the
/// closest intersection with the surface and votes "inside" when the ray exits
/// the surface there (ray direction dot outward normal > 0). Majority voting
/// avoids mistakes when a single ray grazes an edge or a vertex, following the
/// approach suggested in Müller's "Writing a Tetrahedralizer for Blender".
fn point_inside_surface(point: [f64; 3], surface: &SurfaceIndex, diagonal: f64) -> bool {
    const DIRECTIONS: [[f64; 3]; 5] = [
        [1.0, 0.137, 0.271],
        [-0.371, 1.0, 0.193],
        [0.227, -0.319, 1.0],
        [-0.613, -0.223, -0.753],
        [0.419, -0.587, -0.317],
    ];
    let t_epsilon = (diagonal * 1e-12).max(1e-15);
    let mut inside_votes = 0usize;
    for direction in DIRECTIONS {
        let length = dot(direction, direction).sqrt();
        let direction = [
            direction[0] / length,
            direction[1] / length,
            direction[2] / length,
        ];
        if ray_exits_surface(point, direction, surface, t_epsilon) {
            inside_votes += 1;
        }
    }
    inside_votes * 2 > DIRECTIONS.len()
}

fn distance_sq_to_surface(point: [f64; 3], surface: &SurfaceMesh) -> f64 {
    let mut best = f64::INFINITY;
    for &[ia, ib, ic] in &surface.triangles {
        let a = surface.positions[ia as usize];
        let b = surface.positions[ib as usize];
        let c = surface.positions[ic as usize];
        best = best.min(point_triangle_distance_sq(point, a, b, c));
    }
    best
}

/// Squared distance from a point to a triangle (closest point on the triangle).
fn point_triangle_distance_sq(point: [f64; 3], a: [f64; 3], b: [f64; 3], c: [f64; 3]) -> f64 {
    let ab = sub(b, a);
    let ac = sub(c, a);
    let ap = sub(point, a);
    let d1 = dot(ab, ap);
    let d2 = dot(ac, ap);
    if d1 <= 0.0 && d2 <= 0.0 {
        return dot(ap, ap);
    }

    let bp = sub(point, b);
    let d3 = dot(ab, bp);
    let d4 = dot(ac, bp);
    if d3 >= 0.0 && d4 <= d3 {
        return dot(bp, bp);
    }

    let vc = d1 * d4 - d3 * d2;
    if vc <= 0.0 && d1 >= 0.0 && d3 <= 0.0 {
        let v = d1 / (d1 - d3);
        let q = add_scaled(a, ab, v);
        let d = sub(point, q);
        return dot(d, d);
    }

    let cp = sub(point, c);
    let d5 = dot(ab, cp);
    let d6 = dot(ac, cp);
    if d6 >= 0.0 && d5 <= d6 {
        return dot(cp, cp);
    }

    let vb = d5 * d2 - d1 * d6;
    if vb <= 0.0 && d2 >= 0.0 && d6 <= 0.0 {
        let w = d2 / (d2 - d6);
        let q = add_scaled(a, ac, w);
        let d = sub(point, q);
        return dot(d, d);
    }

    let va = d3 * d6 - d5 * d4;
    if va <= 0.0 && (d4 - d3) >= 0.0 && (d5 - d6) >= 0.0 {
        let w = (d4 - d3) / ((d4 - d3) + (d5 - d6));
        let q = add_scaled(b, sub(c, b), w);
        let d = sub(point, q);
        return dot(d, d);
    }

    let denom = va + vb + vc;
    if !denom.is_finite() || denom.abs() <= 1e-30 {
        return f64::INFINITY;
    }
    let v = vb / denom;
    let w = vc / denom;
    let q = [
        a[0] + ab[0] * v + ac[0] * w,
        a[1] + ab[1] * v + ac[1] * w,
        a[2] + ab[2] * v + ac[2] * w,
    ];
    let d = sub(point, q);
    dot(d, d)
}

fn add_scaled(origin: [f64; 3], direction: [f64; 3], scale: f64) -> [f64; 3] {
    [
        origin[0] + direction[0] * scale,
        origin[1] + direction[1] * scale,
        origin[2] + direction[2] * scale,
    ]
}

fn ray_exits_surface(
    origin: [f64; 3],
    direction: [f64; 3],
    surface: &SurfaceIndex,
    t_epsilon: f64,
) -> bool {
    let origin = BvhPoint(origin);
    let direction = BvhPoint(direction);
    let triangles = &surface.triangles;
    let hit = surface
        .bvh
        .ray_cast(&origin, &direction, |ray_origin, ray_dir, index| {
            let tri = triangles[*index as usize];
            let ray_dir = ray_dir.0;
            let pvec = cross(ray_dir, tri.edge2);
            let det = dot(tri.edge1, pvec);
            if det.abs() <= 1e-18 {
                return None;
            }
            let inv_det = 1.0 / det;
            let tvec = sub(ray_origin.0, tri.a);
            let u = dot(tvec, pvec) * inv_det;
            if !(-1e-12..=1.0 + 1e-12).contains(&u) {
                return None;
            }
            let qvec = cross(tvec, tri.edge1);
            let v = dot(ray_dir, qvec) * inv_det;
            if v < -1e-12 || u + v > 1.0 + 1e-12 {
                return None;
            }
            let t = dot(tri.edge2, qvec) * inv_det;
            if t <= t_epsilon {
                return None;
            }
            Some((t as f32, dot(ray_dir, tri.normal) > 0.0))
        });
    hit.is_some_and(|(_, exits)| exits)
}

/// Deterministic perturbation in normalized coordinates. This removes exact
/// cospherical degeneracies while being far smaller than typical vertex
/// welding tolerances.
fn perturbed_point(index: usize, point: [f64; 3], center: [f64; 3], scale: f64) -> [f64; 3] {
    let base = (index as u64).wrapping_mul(3);
    let jitter = |offset: u64| -> f64 {
        let value = splitmix64(base.wrapping_add(offset));
        ((value >> 11) as f64 / (1u64 << 53) as f64 - 0.5) * PERTURBATION
    };
    [
        (point[0] - center[0]) / scale + jitter(0),
        (point[1] - center[1]) / scale + jitter(1),
        (point[2] - center[2]) / scale + jitter(2),
    ]
}

fn splitmix64(mut x: u64) -> u64 {
    x = x.wrapping_add(0x9E37_79B9_7F4A_7C15);
    x = (x ^ (x >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
    x = (x ^ (x >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
    x ^ (x >> 31)
}

/// Positive when `p` is strictly inside the circumsphere of the positively
/// oriented tetrahedron `(a, b, c, d)`.
fn insphere(coords: &[[f64; 3]], tet: [usize; 4], p: usize) -> f64 {
    let a = coords[tet[0]];
    let b = coords[tet[1]];
    let c = coords[tet[2]];
    let d = coords[tet[3]];
    let q = coords[p];

    let relative = |v: [f64; 3]| -> [f64; 4] {
        let dx = v[0] - q[0];
        let dy = v[1] - q[1];
        let dz = v[2] - q[2];
        [dx, dy, dz, dx * dx + dy * dy + dz * dz]
    };
    let ra = relative(a);
    let rb = relative(b);
    let rc = relative(c);
    let rd = relative(d);

    let det = ra[0]
        * det3(
            rb[1], rb[2], rb[3], rc[1], rc[2], rc[3], rd[1], rd[2], rd[3],
        )
        - ra[1]
            * det3(
                rb[0], rb[2], rb[3], rc[0], rc[2], rc[3], rd[0], rd[2], rd[3],
            )
        + ra[2]
            * det3(
                rb[0], rb[1], rb[3], rc[0], rc[1], rc[3], rd[0], rd[1], rd[3],
            )
        - ra[3]
            * det3(
                rb[0], rb[1], rb[2], rc[0], rc[1], rc[2], rd[0], rd[1], rd[2],
            );

    // With rows (a-p, |a-p|^2)..(d-p, |d-p|^2), the determinant is negative
    // for a point inside the sphere of a positively oriented tetrahedron.
    -det
}

#[allow(clippy::too_many_arguments)]
fn det3(a: f64, b: f64, c: f64, d: f64, e: f64, f: f64, g: f64, h: f64, i: f64) -> f64 {
    a * (e * i - f * h) - b * (d * i - f * g) + c * (d * h - e * g)
}

fn sorted_usize(mut face: [usize; 3]) -> [usize; 3] {
    face.sort_unstable();
    face
}

fn sorted_u32(mut face: [u32; 3]) -> [u32; 3] {
    face.sort_unstable();
    face
}

/// Parity of a face permutation relative to its sorted node order.
fn face_parity(face: [u32; 3]) -> bool {
    let mut key = face;
    key.sort_unstable();
    // Find the permutation that maps sorted order to the oriented face and
    // return whether it is even.
    let mut inversions = 0usize;
    for i in 0..3 {
        for j in (i + 1)..3 {
            let rank_i = key.iter().position(|&v| v == face[i]).unwrap_or(0);
            let rank_j = key.iter().position(|&v| v == face[j]).unwrap_or(0);
            if rank_i > rank_j {
                inversions += 1;
            }
        }
    }
    inversions.is_multiple_of(2)
}

fn triangle_samples(a: [f64; 3], b: [f64; 3], c: [f64; 3]) -> [[f64; 3]; 4] {
    [
        [
            (a[0] + b[0] + c[0]) / 3.0,
            (a[1] + b[1] + c[1]) / 3.0,
            (a[2] + b[2] + c[2]) / 3.0,
        ],
        [
            (a[0] + b[0]) * 0.5,
            (a[1] + b[1]) * 0.5,
            (a[2] + b[2]) * 0.5,
        ],
        [
            (b[0] + c[0]) * 0.5,
            (b[1] + c[1]) * 0.5,
            (b[2] + c[2]) * 0.5,
        ],
        [
            (c[0] + a[0]) * 0.5,
            (c[1] + a[1]) * 0.5,
            (c[2] + a[2]) * 0.5,
        ],
    ]
}

fn point_on_triangles(
    point: [f64; 3],
    positions: &[[f64; 3]],
    triangles: &[[u32; 3]],
    distance_tolerance: f64,
    barycentric_tolerance: f64,
) -> bool {
    triangles.iter().any(|&[ia, ib, ic]| {
        let a = positions[ia as usize];
        let b = positions[ib as usize];
        let c = positions[ic as usize];
        point_in_triangle_3d(point, a, b, c, distance_tolerance, barycentric_tolerance)
    })
}

fn point_in_triangle_3d(
    point: [f64; 3],
    a: [f64; 3],
    b: [f64; 3],
    c: [f64; 3],
    distance_tolerance: f64,
    barycentric_tolerance: f64,
) -> bool {
    let ab = sub(b, a);
    let ac = sub(c, a);
    let normal = cross(ab, ac);
    let normal_length = dot(normal, normal).sqrt();
    if !normal_length.is_finite() || normal_length <= 0.0 {
        return false;
    }
    let ap = sub(point, a);
    if (dot(ap, normal) / normal_length).abs() > distance_tolerance {
        return false;
    }

    let d00 = dot(ab, ab);
    let d01 = dot(ab, ac);
    let d11 = dot(ac, ac);
    let denom = d00 * d11 - d01 * d01;
    if !denom.is_finite() || denom.abs() <= 1e-30 {
        return false;
    }
    let d20 = dot(ap, ab);
    let d21 = dot(ap, ac);
    let v = (d11 * d20 - d01 * d21) / denom;
    let w = (d00 * d21 - d01 * d20) / denom;
    let u = 1.0 - v - w;
    u >= -barycentric_tolerance && v >= -barycentric_tolerance && w >= -barycentric_tolerance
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
