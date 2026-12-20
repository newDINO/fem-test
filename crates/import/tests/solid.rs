use fem_import::{
    ImportError, SolidImportOptions, TetrahedralizationOptions, load_stl_solid_bytes,
    load_stl_solid_bytes_with_tetra_options,
};
use fem_types::{Element, signed_volume6};

fn ascii_stl(faces: &[[[f64; 3]; 3]], name: &str) -> Vec<u8> {
    let mut source = format!("solid {name}\n");
    for [a, b, c] in faces {
        source.push_str("facet normal 0 0 0\nouter loop\n");
        for p in [a, b, c] {
            source.push_str(&format!("vertex {} {} {}\n", p[0], p[1], p[2]));
        }
        source.push_str("endloop\nendfacet\n");
    }
    source.push_str(&format!("endsolid {name}\n"));
    source.into_bytes()
}

fn cube_faces() -> Vec<[[f64; 3]; 3]> {
    let v = [
        [0.0, 0.0, 0.0],
        [1.0, 0.0, 0.0],
        [1.0, 1.0, 0.0],
        [0.0, 1.0, 0.0],
        [0.0, 0.0, 1.0],
        [1.0, 0.0, 1.0],
        [1.0, 1.0, 1.0],
        [0.0, 1.0, 1.0],
    ];
    let ids = [
        [0, 3, 2],
        [0, 2, 1],
        [4, 5, 6],
        [4, 6, 7],
        [0, 1, 5],
        [0, 5, 4],
        [3, 7, 6],
        [3, 6, 2],
        [0, 4, 7],
        [0, 7, 3],
        [1, 2, 6],
        [1, 6, 5],
    ];
    ids.iter().map(|&[a, b, c]| [v[a], v[b], v[c]]).collect()
}

fn tetrahedron_faces() -> Vec<[[f64; 3]; 3]> {
    let v = [
        [0.0, 0.0, 0.0],
        [1.0, 0.0, 0.0],
        [0.0, 1.0, 0.0],
        [0.0, 0.0, 1.0],
    ];
    let ids = [[0, 2, 1], [0, 1, 3], [0, 3, 2], [1, 2, 3]];
    ids.iter().map(|&[a, b, c]| [v[a], v[b], v[c]]).collect()
}

fn l_prism_faces() -> Vec<[[f64; 3]; 3]> {
    let polygon = [
        [0.0, 0.0],
        [2.0, 0.0],
        [2.0, 1.0],
        [1.0, 1.0],
        [1.0, 2.0],
        [0.0, 2.0],
    ];
    let triangles2d = [[0, 1, 2], [0, 2, 3], [0, 3, 5], [3, 4, 5]];
    let mut faces = Vec::new();
    for &[a, b, c] in &triangles2d {
        let p = |i: usize, z: f64| [polygon[i][0], polygon[i][1], z];
        // Bottom faces reversed for outward -z normals.
        faces.push([p(a, 0.0), p(c, 0.0), p(b, 0.0)]);
        // Top faces keep CCW order for outward +z normals.
        faces.push([p(a, 1.0), p(b, 1.0), p(c, 1.0)]);
    }
    for i in 0..polygon.len() {
        let j = (i + 1) % polygon.len();
        let p = |index: usize, z: f64| [polygon[index][0], polygon[index][1], z];
        faces.push([p(i, 0.0), p(j, 0.0), p(j, 1.0)]);
        faces.push([p(i, 0.0), p(j, 1.0), p(i, 1.0)]);
    }
    faces
}

fn total_volume(mesh: &fem_types::Mesh) -> f64 {
    mesh.elements
        .iter()
        .map(|element| match *element {
            Element::Tet4(tet) => {
                let [a, b, c, d] = mesh.node_coords(&tet);
                signed_volume6(a, b, c, d) / 6.0
            }
            _ => panic!("expected Tet4"),
        })
        .sum()
}

#[test]
fn tetrahedralizes_a_closed_cube() {
    let bytes = ascii_stl(&cube_faces(), "cube");
    let (mesh, report) =
        load_stl_solid_bytes(&bytes, SolidImportOptions::default()).expect("cube should work");

    assert_eq!(mesh.nodes.len(), 8);
    assert!(!mesh.elements.is_empty());
    assert_eq!(mesh.elements.len(), report.tetrahedra);
    assert!(mesh.elements.iter().all(|e| matches!(e, Element::Tet4(_))));
    mesh.validate().unwrap();
    assert!((total_volume(&mesh) - 1.0).abs() < 1e-9);
    assert_eq!(report.imported_triangles, 12);
}

#[test]
fn tetrahedralizes_a_rectangular_box() {
    let mut faces = cube_faces();
    for triangle in &mut faces {
        for point in triangle {
            point[0] *= 10.0;
            point[1] *= 2.0;
            point[2] *= 0.5;
        }
    }
    let bytes = ascii_stl(&faces, "box");
    let (mesh, _) =
        load_stl_solid_bytes(&bytes, SolidImportOptions::default()).expect("box should work");
    mesh.validate().unwrap();
    assert_eq!(mesh.nodes.len(), 8);
    assert!((total_volume(&mesh) - 10.0).abs() < 1e-8);
}

#[test]
fn tetrahedralizes_a_single_tetrahedron() {
    let bytes = ascii_stl(&tetrahedron_faces(), "tet");
    let (mesh, _) =
        load_stl_solid_bytes(&bytes, SolidImportOptions::default()).expect("tet should work");

    assert_eq!(mesh.nodes.len(), 4);
    assert_eq!(mesh.elements.len(), 1);
    mesh.validate().unwrap();
    assert!((total_volume(&mesh) - 1.0 / 6.0).abs() < 1e-12);
}

#[test]
fn repairs_inconsistent_triangle_winding() {
    let mut faces = cube_faces();
    faces[0].swap(1, 2);
    faces[5].swap(1, 2);
    let bytes = ascii_stl(&faces, "flipped");
    let (mesh, report) = load_stl_solid_bytes(&bytes, SolidImportOptions::default()).unwrap();

    assert_eq!(mesh.nodes.len(), 8);
    assert!(report.flipped_triangles > 0);
    mesh.validate().unwrap();
    assert!((total_volume(&mesh) - 1.0).abs() < 1e-9);
}

#[test]
fn rejects_an_open_surface() {
    let mut faces = cube_faces();
    faces.pop();
    let bytes = ascii_stl(&faces, "open");
    let error = load_stl_solid_bytes(&bytes, SolidImportOptions::default()).unwrap_err();
    assert!(matches!(error, ImportError::OpenSurface(_)));
}

#[test]
fn rejects_multiple_disconnected_shells() {
    let mut faces = tetrahedron_faces();
    for triangle in tetrahedron_faces() {
        faces.push(triangle.map(|p| [p[0] + 5.0, p[1], p[2]]));
    }
    let bytes = ascii_stl(&faces, "two_shells");
    let error = load_stl_solid_bytes(&bytes, SolidImportOptions::default()).unwrap_err();
    assert!(matches!(error, ImportError::UnsupportedSurface(_)));
}

#[test]
fn filters_exterior_tets_for_a_nonconvex_solid() {
    let bytes = ascii_stl(&l_prism_faces(), "l_prism");
    let (mesh, report) =
        load_stl_solid_bytes(&bytes, SolidImportOptions::default()).expect("L prism should work");
    mesh.validate().unwrap();
    assert!((total_volume(&mesh) - 3.0).abs() < 1e-9);
    assert!(report.removed_exterior_tetrahedra > 0);
    assert!((report.mesh_volume - report.input_volume).abs() < 1e-9);
    assert!(report.min_tet_quality > 0.0);
}

#[test]
fn interior_sampling_adds_used_points_and_preserves_conforming_boundary() {
    let bytes = ascii_stl(&cube_faces(), "cube");
    let options = TetrahedralizationOptions {
        interior_resolution: 4,
        min_quality: 0.0,
    };
    let (mesh, report) =
        load_stl_solid_bytes_with_tetra_options(&bytes, SolidImportOptions::default(), &options)
            .unwrap();

    assert!(report.surface_conforming);
    assert!(report.interior_points > 0);
    assert_eq!(mesh.nodes.len(), 8 + report.interior_points);
    mesh.validate().unwrap();
    assert!((total_volume(&mesh) - 1.0).abs() < 1e-9);
    assert!(report.min_tet_quality > 0.0);
}

#[test]
fn minimum_quality_threshold_rejects_poor_meshes() {
    let bytes = ascii_stl(&cube_faces(), "cube");
    let options = TetrahedralizationOptions {
        interior_resolution: 0,
        min_quality: 0.99,
    };
    let error =
        load_stl_solid_bytes_with_tetra_options(&bytes, SolidImportOptions::default(), &options)
            .unwrap_err();
    assert!(matches!(error, ImportError::Tetrahedralization(_)));
}
