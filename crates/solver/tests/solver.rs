use fem_import::{DropAxis, StlImportOptions, load_stl};
use fem_solver::{
    Analysis, BoundaryConditions, Element, Material, MaterialExt, MaterialId, Mesh, Model, Node,
    NodeId, PlaneModel, Section, SectionAssignment, SectionId, solve,
};

fn single_triangle() -> Mesh {
    Mesh {
        nodes: vec![
            Node {
                position: [0.0, 0.0, 0.0],
            },
            Node {
                position: [1.0, 0.0, 0.0],
            },
            Node {
                position: [0.0, 1.0, 0.0],
            },
        ],
        elements: vec![Element::Tri3([NodeId(0), NodeId(1), NodeId(2)])],
    }
}

fn uniform(mesh: Mesh, material: Material) -> Model {
    Model::uniform(mesh, PlaneModel::PlaneStress, material)
}

#[test]
fn patch_test_all_prescribed() {
    let model = uniform(single_triangle(), Material::isotropic(1000.0, 0.25));
    let mut bc = BoundaryConditions::default();
    // u_x = 0.01*x, u_y = -0.005*y
    let displacement = [(0.0, 0.0), (0.01, 0.0), (0.0, -0.005)];
    for (i, (ux, uy)) in displacement.iter().enumerate() {
        let node = NodeId(i as u32);
        bc.prescribed.insert(fem_solver::DofId(node.0 * 2), *ux);
        bc.prescribed.insert(fem_solver::DofId(node.0 * 2 + 1), *uy);
    }

    let result = solve(&model, &bc).unwrap();
    let stress = result.stresses[0].samples[0].stress;
    let d = model.materials[0].d_matrix_plane(model.analysis.plane_model().unwrap());
    let expected = d * nalgebra::Vector3::new(0.01, -0.005, 0.0);
    assert!((stress[0] - expected[0]).abs() < 1e-10);
    assert!((stress[1] - expected[1]).abs() < 1e-10);
    assert!((stress[2]).abs() < 1e-10);
    assert!((stress[3] - expected[2]).abs() < 1e-10);
}

#[test]
fn rigid_body_translation_has_zero_stress() {
    let model = uniform(single_triangle(), Material::default());
    let mut bc = BoundaryConditions::default();
    for i in 0..3 {
        let node = NodeId(i);
        bc.prescribed.insert(fem_solver::DofId(node.0 * 2), 1.0);
        bc.prescribed.insert(fem_solver::DofId(node.0 * 2 + 1), 2.0);
    }
    let result = solve(&model, &bc).unwrap();
    assert!(result.stresses[0].max_von_mises() < 1e-9);
}

#[test]
fn insufficient_constraints_is_reported() {
    let model = uniform(single_triangle(), Material::default());
    let bc = BoundaryConditions::default();
    let error = solve(&model, &bc).unwrap_err();
    assert!(matches!(
        error,
        fem_solver::FemError::InsufficientConstraints { count: 0 }
    ));
}

fn rectangle_mesh(nx: usize, ny: usize, width: f64, height: f64) -> Mesh {
    let mut nodes = Vec::new();
    for j in 0..=ny {
        for i in 0..=nx {
            nodes.push(Node {
                position: [
                    width * i as f64 / nx as f64,
                    height * j as f64 / ny as f64,
                    0.0,
                ],
            });
        }
    }
    let idx = |i: usize, j: usize| NodeId((j * (nx + 1) + i) as u32);
    let mut elements = Vec::new();
    for j in 0..ny {
        for i in 0..nx {
            let a = idx(i, j);
            let b = idx(i + 1, j);
            let c = idx(i + 1, j + 1);
            let d = idx(i, j + 1);
            elements.push(Element::Tri3([a, b, c]));
            elements.push(Element::Tri3([a, c, d]));
        }
    }
    Mesh { nodes, elements }
}

#[test]
fn cantilever_solves_and_balances_reactions() {
    let model = uniform(
        rectangle_mesh(8, 2, 10.0, 2.0),
        Material::isotropic(1000.0, 0.3),
    );
    let mut bc = BoundaryConditions::default();
    for node in 0..=2 {
        let node = NodeId((node * 9) as u32); // left edge, j=0..2
        bc.prescribed.insert(fem_solver::DofId(node.0 * 2), 0.0);
        bc.prescribed.insert(fem_solver::DofId(node.0 * 2 + 1), 0.0);
    }
    let tip_nodes = [NodeId(8), NodeId(17), NodeId(26)];
    let force_per_node = -10.0 / tip_nodes.len() as f64;
    for node in tip_nodes {
        bc.forces
            .insert(fem_solver::DofId(node.0 * 2 + 1), force_per_node);
    }

    let result = solve(&model, &bc).unwrap();
    assert!(result.max_displacement > 0.0);
    assert!(result.max_residual < 1e-8);

    let total_y_reaction: f64 = (0..model.mesh.nodes.len())
        .map(|i| result.reactions[i * 2 + 1])
        .sum();
    assert!((total_y_reaction - 10.0).abs() < 1e-8);
}

#[test]
fn per_element_sections_use_their_own_material() {
    let mut model = uniform(
        rectangle_mesh(1, 1, 1.0, 1.0),
        Material::isotropic(1000.0, 0.25),
    );
    model.materials.push(Material::isotropic(2000.0, 0.25));
    model.sections.push(Section {
        material: MaterialId(1),
        thickness: 1.0,
    });
    model.element_sections = SectionAssignment::PerElement(vec![SectionId(0), SectionId(1)]);

    let mut bc = BoundaryConditions::default();
    for (index, node) in model.mesh.nodes.iter().enumerate() {
        bc.prescribed
            .insert(fem_solver::DofId(index as u32 * 2), 0.01 * node.position[0]);
        bc.prescribed.insert(
            fem_solver::DofId(index as u32 * 2 + 1),
            -0.005 * node.position[1],
        );
    }

    let result = solve(&model, &bc).unwrap();
    let strain = nalgebra::Vector3::new(0.01, -0.005, 0.0);

    for stress in &result.stresses {
        let material = model.material_for(stress.element).unwrap();
        let expected = material.d_matrix_plane(model.analysis.plane_model().unwrap()) * strain;
        for sample in &stress.samples {
            let actual = [sample.stress[0], sample.stress[1], sample.stress[3]];
            for component in 0..3 {
                assert!((actual[component] - expected[component]).abs() < 1e-10);
            }
        }
    }

    assert!(
        (result.stresses[0].samples[0].stress[0] - result.stresses[1].samples[0].stress[0]).abs()
            > 1e-6,
        "the two materials should produce different stresses"
    );
}

#[test]
fn rejects_invalid_section_assignments() {
    let bc = BoundaryConditions::default();

    let mut model = uniform(single_triangle(), Material::default());
    model.element_sections = SectionAssignment::PerElement(Vec::new());
    assert!(matches!(
        solve(&model, &bc).unwrap_err(),
        fem_solver::FemError::InvalidMaterial(_)
    ));

    let mut model = uniform(single_triangle(), Material::default());
    model.element_sections = SectionAssignment::PerElement(vec![SectionId(1)]);
    assert!(matches!(
        solve(&model, &bc).unwrap_err(),
        fem_solver::FemError::InvalidMaterial(_)
    ));

    let mut model = uniform(single_triangle(), Material::default());
    model.element_sections = SectionAssignment::Uniform(SectionId(2));
    assert!(matches!(
        solve(&model, &bc).unwrap_err(),
        fem_solver::FemError::InvalidMaterial(_)
    ));

    let mut model = uniform(single_triangle(), Material::default());
    model.materials.clear();
    assert!(matches!(
        solve(&model, &bc).unwrap_err(),
        fem_solver::FemError::InvalidMaterial(_)
    ));
}

#[test]
fn section_thickness_scales_plane_stress_stiffness() {
    let mesh = rectangle_mesh(1, 1, 1.0, 1.0);
    let mut bc = BoundaryConditions::default();
    for (index, node) in mesh.nodes.iter().enumerate() {
        bc.prescribed
            .insert(fem_solver::DofId(index as u32 * 2), 0.01 * node.position[0]);
        bc.prescribed.insert(
            fem_solver::DofId(index as u32 * 2 + 1),
            -0.005 * node.position[1],
        );
    }

    let thin = Model::uniform(
        mesh.clone(),
        PlaneModel::PlaneStress,
        Material::isotropic(1000.0, 0.25),
    )
    .with_thickness(1.0);
    let thick = thin.clone().with_thickness(2.0);

    // Prescribed uniform strain: stress does not depend on thickness, but the
    // reaction forces do.
    let thin_result = solve(&thin, &bc).unwrap();
    let thick_result = solve(&thick, &bc).unwrap();
    for (thin, thick) in thin_result.reactions.iter().zip(&thick_result.reactions) {
        assert!((thick - 2.0 * thin).abs() < 1e-9);
    }
}

fn anisotropic_stiffness() -> [[f64; 3]; 3] {
    [
        [1000.0, 250.0, 100.0],
        [250.0, 800.0, 50.0],
        [100.0, 50.0, 300.0],
    ]
}

#[test]
fn anisotropic_patch_test_uses_the_given_stiffness() {
    let stiffness = anisotropic_stiffness();
    let model = Model::uniform(
        single_triangle(),
        PlaneModel::PlaneStress,
        Material::anisotropic(stiffness, PlaneModel::PlaneStress, [0.0; 3]),
    );

    let strain = [0.01, -0.004, 0.003];
    let shear_strain = 0.5 * strain[2];
    let mut bc = BoundaryConditions::default();
    let displacement = [
        (0.0, 0.0),
        (strain[0], shear_strain),
        (shear_strain, strain[1]),
    ];
    for (index, (ux, uy)) in displacement.iter().enumerate() {
        bc.prescribed
            .insert(fem_solver::DofId(index as u32 * 2), *ux);
        bc.prescribed
            .insert(fem_solver::DofId(index as u32 * 2 + 1), *uy);
    }

    let result = solve(&model, &bc).unwrap();
    let c = nalgebra::Matrix3::new(
        stiffness[0][0],
        stiffness[0][1],
        stiffness[0][2],
        stiffness[1][0],
        stiffness[1][1],
        stiffness[1][2],
        stiffness[2][0],
        stiffness[2][1],
        stiffness[2][2],
    );
    let expected = c * nalgebra::Vector3::new(strain[0], strain[1], strain[2]);
    let actual = [
        result.stresses[0].samples[0].stress[0],
        result.stresses[0].samples[0].stress[1],
        result.stresses[0].samples[0].stress[3],
    ];
    for component in 0..3 {
        assert!((actual[component] - expected[component]).abs() < 1e-9);
    }
    assert_eq!(result.stresses[0].samples[0].sigma_z(), 0.0);
}

#[test]
fn anisotropic_plane_strain_returns_the_configured_sigma_z() {
    let stiffness = anisotropic_stiffness();
    let sigma_z_row = [0.1, 0.2, 0.3];
    let model = Model::uniform(
        single_triangle(),
        PlaneModel::PlaneStrain,
        Material::anisotropic(stiffness, PlaneModel::PlaneStrain, sigma_z_row),
    );

    let mut bc = BoundaryConditions::default();
    let displacement = [(0.0, 0.0), (0.01, 0.0), (0.0, -0.004)];
    for (index, (ux, uy)) in displacement.iter().enumerate() {
        bc.prescribed
            .insert(fem_solver::DofId(index as u32 * 2), *ux);
        bc.prescribed
            .insert(fem_solver::DofId(index as u32 * 2 + 1), *uy);
    }

    let result = solve(&model, &bc).unwrap();
    let stress = result.stresses[0].samples[0].stress;
    let expected =
        sigma_z_row[0] * stress[0] + sigma_z_row[1] * stress[1] + sigma_z_row[2] * stress[3];
    assert!((result.stresses[0].samples[0].sigma_z() - expected).abs() < 1e-9);
}

#[test]
fn rejects_invalid_anisotropic_stiffness() {
    let bc = BoundaryConditions::default();

    let asymmetric = [[1000.0, 100.0, 0.0], [0.0, 1000.0, 0.0], [0.0, 0.0, 300.0]];
    let model = Model::uniform(
        single_triangle(),
        PlaneModel::PlaneStress,
        Material::anisotropic(asymmetric, PlaneModel::PlaneStress, [0.0; 3]),
    );
    assert!(matches!(
        solve(&model, &bc).unwrap_err(),
        fem_solver::FemError::InvalidMaterial(_)
    ));

    let indefinite = [[1.0, 2.0, 0.0], [2.0, 1.0, 0.0], [0.0, 0.0, 1.0]];
    let model = Model::uniform(
        single_triangle(),
        PlaneModel::PlaneStress,
        Material::anisotropic(indefinite, PlaneModel::PlaneStress, [0.0; 3]),
    );
    assert!(matches!(
        solve(&model, &bc).unwrap_err(),
        fem_solver::FemError::InvalidMaterial(_)
    ));

    let model = Model::uniform(
        single_triangle(),
        PlaneModel::PlaneStress,
        Material::anisotropic(anisotropic_stiffness(), PlaneModel::PlaneStrain, [0.0; 3]),
    );
    assert!(matches!(
        solve(&model, &bc).unwrap_err(),
        fem_solver::FemError::InvalidMaterial(_)
    ));
}

#[test]
fn loads_the_bundled_sample_plate() {
    let path = concat!(env!("CARGO_MANIFEST_DIR"), "/../../assets/plate.stl");
    let (mesh, report) = load_stl(path, StlImportOptions::default()).unwrap();
    assert_eq!(report.drop_axis, DropAxis::Z);
    assert!(mesh.nodes.len() > 4);
    assert!(mesh.elements.len() > 4);
    assert_eq!(mesh.elements.len(), report.imported_triangles);

    // The sample should be solvable as a cantilever.
    let mut bc = BoundaryConditions::default();
    let mut left_nodes: Vec<NodeId> = mesh
        .nodes
        .iter()
        .enumerate()
        .filter(|(_, node)| node.position[0] == 0.0)
        .map(|(index, _)| NodeId(index as u32))
        .collect();
    left_nodes.sort();
    assert!(!left_nodes.is_empty());
    for node in left_nodes {
        bc.set_prescribed(fem_solver::DofId(node.0 * 2), 0.0);
        bc.set_prescribed(fem_solver::DofId(node.0 * 2 + 1), 0.0);
    }
    let tip_right = mesh
        .nodes
        .iter()
        .map(|node| node.position[0])
        .fold(f64::NEG_INFINITY, f64::max);
    let tip_nodes: Vec<NodeId> = mesh
        .nodes
        .iter()
        .enumerate()
        .filter(|(_, node)| (node.position[0] - tip_right).abs() < 1e-9)
        .map(|(index, _)| NodeId(index as u32))
        .collect();
    for node in &tip_nodes {
        bc.set_force(fem_solver::DofId(node.0 * 2 + 1), -1.0);
    }

    let model = Model::uniform(mesh, PlaneModel::PlaneStress, Material::default());
    let result = solve(&model, &bc).unwrap();
    assert!(result.max_displacement > 0.0);
    assert!(result.max_residual < 1e-9);
}

fn single_tri6() -> Mesh {
    Mesh {
        nodes: vec![
            Node {
                position: [0.0, 0.0, 0.0],
            },
            Node {
                position: [1.0, 0.0, 0.0],
            },
            Node {
                position: [0.0, 1.0, 0.0],
            },
            Node {
                position: [0.5, 0.0, 0.0],
            },
            Node {
                position: [0.5, 0.5, 0.0],
            },
            Node {
                position: [0.0, 0.5, 0.0],
            },
        ],
        elements: vec![Element::Tri6([
            NodeId(0),
            NodeId(1),
            NodeId(2),
            NodeId(3),
            NodeId(4),
            NodeId(5),
        ])],
    }
}

#[test]
fn tri6_constant_strain_patch_test() {
    let model = uniform(single_tri6(), Material::isotropic(1000.0, 0.25));
    let strain = [0.01, -0.005, 0.003];
    let mut bc = BoundaryConditions::default();
    for (index, node) in model.mesh.nodes.iter().enumerate() {
        let x = node.position[0];
        let y = node.position[1];
        let ux = strain[0] * x + 0.5 * strain[2] * y;
        let uy = 0.5 * strain[2] * x + strain[1] * y;
        bc.prescribed
            .insert(fem_solver::DofId(index as u32 * 2), ux);
        bc.prescribed
            .insert(fem_solver::DofId(index as u32 * 2 + 1), uy);
    }

    let result = solve(&model, &bc).unwrap();
    assert_eq!(result.stresses[0].samples.len(), 6);
    let d = model.materials[0].d_matrix_plane(model.analysis.plane_model().unwrap());
    let expected = d * nalgebra::Vector3::new(strain[0], strain[1], strain[2]);
    for sample in &result.stresses[0].samples {
        let actual = [sample.stress[0], sample.stress[1], sample.stress[3]];
        for component in 0..3 {
            assert!((actual[component] - expected[component]).abs() < 1e-9);
        }
    }
}

#[test]
fn tri6_quadratic_displacement_recovers_linear_stress() {
    let model = uniform(single_tri6(), Material::isotropic(1000.0, 0.25));
    let mut bc = BoundaryConditions::default();
    for (index, node) in model.mesh.nodes.iter().enumerate() {
        let x = node.position[0];
        bc.prescribed
            .insert(fem_solver::DofId(index as u32 * 2), 0.01 * x * x);
        bc.prescribed
            .insert(fem_solver::DofId(index as u32 * 2 + 1), 0.0);
    }

    let result = solve(&model, &bc).unwrap();
    let d = model.materials[0].d_matrix_plane(model.analysis.plane_model().unwrap());
    for sample in &result.stresses[0].samples {
        // For this element the reference coordinate u equals physical x.
        let expected = d * nalgebra::Vector3::new(0.02 * sample.local[0], 0.0, 0.0);
        let actual = [sample.stress[0], sample.stress[1], sample.stress[3]];
        for component in 0..3 {
            assert!(
                (actual[component] - expected[component]).abs() < 1e-9,
                "local {:?} component {component}: got {}, expected {}",
                sample.local,
                actual[component],
                expected[component]
            );
        }
    }
}

#[test]
fn tri6_cantilever_solves_and_balances_reactions() {
    let mesh = rectangle_mesh(8, 2, 10.0, 2.0).promote_to_tri6().unwrap();
    let model = uniform(mesh, Material::isotropic(1000.0, 0.3));
    let mut bc = BoundaryConditions::default();

    let mut left = 0;
    let mut right = Vec::new();
    for (index, node) in model.mesh.nodes.iter().enumerate() {
        let id = NodeId(index as u32);
        if node.position[0].abs() < 1e-12 {
            bc.prescribed.insert(fem_solver::DofId(id.0 * 2), 0.0);
            bc.prescribed.insert(fem_solver::DofId(id.0 * 2 + 1), 0.0);
            left += 1;
        } else if (node.position[0] - 10.0).abs() < 1e-12 {
            right.push(id);
        }
    }
    assert!(left > 3);
    for &node in &right {
        bc.forces.insert(
            fem_solver::DofId(node.0 * 2 + 1),
            -10.0 / right.len() as f64,
        );
    }

    let result = solve(&model, &bc).unwrap();
    assert!(result.max_displacement > 0.0);
    assert!(result.max_residual < 1e-8);
    for stress in &result.stresses {
        assert_eq!(stress.samples.len(), 6);
    }

    let total_y_reaction: f64 = (0..model.mesh.nodes.len())
        .map(|i| result.reactions[i * 2 + 1])
        .sum();
    assert!((total_y_reaction - 10.0).abs() < 1e-8);
}

fn single_tet4() -> Mesh {
    fem_meshgen::unit_tet4()
}

fn tet4_model(mesh: Mesh, material: Material) -> Model {
    Model::uniform(mesh, Analysis::Solid3D, material)
}

#[test]
fn tet4_rigid_body_modes_have_zero_stress_and_energy() {
    let model = tet4_model(single_tet4(), Material::isotropic(1000.0, 0.25));
    let kernel = fem_solver::element::Tet4Kernel::new(
        0,
        model
            .mesh
            .node_coords(&[NodeId(0), NodeId(1), NodeId(2), NodeId(3)]),
        &model.materials[0],
        Analysis::Solid3D,
    )
    .unwrap();
    assert!((kernel.volume - 1.0 / 6.0).abs() < 1e-15);
    let k = kernel.stiffness();
    for row in 0..12 {
        for col in 0..12 {
            assert!((k[(row, col)] - k[(col, row)]).abs() < 1e-12);
        }
    }
    // Three translations and three rotations are zero-energy modes.
    let translations = [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]];
    let rotations = [
        // rotation about x: u = (0, -z, y)
        [0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 1.0, 0.0, -1.0, 0.0],
        // rotation about y: u = (z, 0, -x)
        [0.0, 0.0, 0.0, 0.0, 0.0, -1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0],
        // rotation about z: u = (-y, x, 0)
        [0.0, 0.0, 0.0, 0.0, 1.0, 0.0, -1.0, 0.0, 0.0, 0.0, 0.0, 0.0],
    ];
    for translation in translations {
        let mut u = nalgebra::SVector::<f64, 12>::zeros();
        for node in 0..4 {
            for c in 0..3 {
                u[3 * node + c] = translation[c];
            }
        }
        assert!(u.dot(&(k * u)).abs() < 1e-10);
    }
    for rotation in rotations {
        let u = nalgebra::SVector::<f64, 12>::from_column_slice(&rotation);
        assert!(u.dot(&(k * u)).abs() < 1e-10);
    }
}

#[test]
fn tet4_uniform_strain_patch_test_matches_isotropic_constitutive_matrix() {
    let model = tet4_model(single_tet4(), Material::isotropic(1000.0, 0.25));
    let strain = [0.01, -0.005, 0.002, 0.003, -0.001, 0.004];
    let mut bc = BoundaryConditions::default();
    let dofs = fem_solver::DofMap::from_analysis(model.mesh.nodes.len(), model.analysis);
    for (index, node) in model.mesh.nodes.iter().enumerate() {
        let x = node.position;
        let ux = strain[0] * x[0] + 0.5 * strain[3] * x[1] + 0.5 * strain[5] * x[2];
        let uy = 0.5 * strain[3] * x[0] + strain[1] * x[1] + 0.5 * strain[4] * x[2];
        let uz = 0.5 * strain[5] * x[0] + 0.5 * strain[4] * x[1] + strain[2] * x[2];
        let id = NodeId(index as u32);
        bc.set_prescribed(dofs.dof(id, 0), ux);
        bc.set_prescribed(dofs.dof(id, 1), uy);
        bc.set_prescribed(dofs.dof(id, 2), uz);
    }

    let result = solve(&model, &bc).unwrap();
    let d = model.materials[0].d_matrix_solid().unwrap();
    let expected = d * nalgebra::Vector6::from_column_slice(&strain);
    let stress = result.stresses[0].samples[0].stress;
    for component in 0..6 {
        assert!((stress[component] - expected[component]).abs() < 1e-9);
    }
    assert!(result.stresses[0].samples[0].von_mises > 0.0);
}

#[test]
fn structured_tet4_box_solves_cantilever_and_balances_reactions() {
    let mesh = fem_meshgen::structured_box_tet4(4, 2, 1, [4.0, 2.0, 1.0]);
    let model = tet4_model(mesh, Material::isotropic(1000.0, 0.3));
    let dofs = fem_solver::DofMap::from_analysis(model.mesh.nodes.len(), model.analysis);
    let mut bc = BoundaryConditions::default();
    let mut loaded = 0;
    for (index, node) in model.mesh.nodes.iter().enumerate() {
        let id = NodeId(index as u32);
        if node.position[0].abs() < 1e-12 {
            for component in 0..3 {
                bc.set_prescribed(dofs.dof(id, component), 0.0);
            }
        }
        if (node.position[0] - 4.0).abs() < 1e-12 && (node.position[2] - 1.0).abs() < 1e-12 {
            loaded += 1;
        }
    }
    for (index, node) in model.mesh.nodes.iter().enumerate() {
        if (node.position[0] - 4.0).abs() < 1e-12 && (node.position[2] - 1.0).abs() < 1e-12 {
            let id = NodeId(index as u32);
            bc.set_force(dofs.dof(id, 1), -10.0 / loaded as f64);
        }
    }

    let result = solve(&model, &bc).unwrap();
    assert_eq!(result.dofs_per_node, 3);
    assert!(result.max_displacement > 0.0);
    assert!(result.max_residual < 1e-7);

    let total_y: f64 = (0..model.mesh.nodes.len())
        .map(|i| result.reactions[i * 3 + 1])
        .sum();
    assert!((total_y - 10.0).abs() < 1e-7);
}

#[test]
fn tet4_rejects_anisotropic_material_and_analysis_mismatch() {
    let anisotropic = Material::anisotropic(
        [
            [1000.0, 250.0, 100.0],
            [250.0, 800.0, 50.0],
            [100.0, 50.0, 300.0],
        ],
        PlaneModel::PlaneStress,
        [0.0; 3],
    );
    let model = tet4_model(single_tet4(), anisotropic);
    let bc = BoundaryConditions::default();
    assert!(matches!(
        solve(&model, &bc).unwrap_err(),
        fem_solver::FemError::InvalidMaterial(_)
    ));

    let mismatch = Model::uniform(
        fem_meshgen::unit_tet4(),
        PlaneModel::PlaneStress,
        Material::default(),
    );
    assert!(matches!(
        solve(&mismatch, &bc).unwrap_err(),
        fem_solver::FemError::AnalysisMismatch(_)
    ));
}

#[test]
fn tet10_uniform_strain_patch_test_matches_isotropic_constitutive_matrix() {
    let mesh = single_tet4().promote_to_tet10().unwrap();
    let model = tet4_model(mesh, Material::isotropic(1000.0, 0.25));
    let strain = [0.01, -0.005, 0.002, 0.003, -0.001, 0.004];
    let mut bc = BoundaryConditions::default();
    let dofs = fem_solver::DofMap::from_analysis(model.mesh.nodes.len(), model.analysis);
    for (index, node) in model.mesh.nodes.iter().enumerate() {
        let p = node.position;
        let ux = strain[0] * p[0] + 0.5 * strain[3] * p[1] + 0.5 * strain[5] * p[2];
        let uy = 0.5 * strain[3] * p[0] + strain[1] * p[1] + 0.5 * strain[4] * p[2];
        let uz = 0.5 * strain[5] * p[0] + 0.5 * strain[4] * p[1] + strain[2] * p[2];
        let id = NodeId(index as u32);
        bc.set_prescribed(dofs.dof(id, 0), ux);
        bc.set_prescribed(dofs.dof(id, 1), uy);
        bc.set_prescribed(dofs.dof(id, 2), uz);
    }

    let result = solve(&model, &bc).unwrap();
    assert_eq!(result.dofs_per_node, 3);
    assert_eq!(result.stresses[0].samples.len(), 10);
    let d = model.materials[0].d_matrix_solid().unwrap();
    let expected = d * nalgebra::Vector6::from_column_slice(&strain);
    for sample in &result.stresses[0].samples {
        for component in 0..6 {
            assert!(
                (sample.stress[component] - expected[component]).abs() < 1e-8,
                "local {:?} component {component}: got {}, expected {}",
                sample.local,
                sample.stress[component],
                expected[component]
            );
        }
    }
}

#[test]
fn tet10_quadratic_displacement_recovers_linear_stress() {
    let mesh = single_tet4().promote_to_tet10().unwrap();
    let model = tet4_model(mesh, Material::isotropic(1000.0, 0.25));
    let mut bc = BoundaryConditions::default();
    let dofs = fem_solver::DofMap::from_analysis(model.mesh.nodes.len(), model.analysis);
    for (index, node) in model.mesh.nodes.iter().enumerate() {
        let id = NodeId(index as u32);
        bc.set_prescribed(dofs.dof(id, 0), 0.01 * node.position[0].powi(2));
        bc.set_prescribed(dofs.dof(id, 1), 0.0);
        bc.set_prescribed(dofs.dof(id, 2), 0.0);
    }

    let result = solve(&model, &bc).unwrap();
    let d = model.materials[0].d_matrix_solid().unwrap();
    for sample in &result.stresses[0].samples {
        // In the straight unit tetrahedron physical x equals L2 = local[0].
        let x = sample.local[0];
        let expected = d * nalgebra::Vector6::new(0.02 * x, 0.0, 0.0, 0.0, 0.0, 0.0);
        for component in 0..6 {
            assert!(
                (sample.stress[component] - expected[component]).abs() < 1e-8,
                "local {:?} component {component}: got {}, expected {}",
                sample.local,
                sample.stress[component],
                expected[component]
            );
        }
    }
}

#[test]
fn tet10_box_cantilever_solves_and_balances_reactions() {
    let mesh = fem_meshgen::structured_box_tet4(2, 1, 1, [2.0, 1.0, 1.0])
        .promote_to_tet10()
        .unwrap();
    let model = tet4_model(mesh, Material::isotropic(1000.0, 0.3));
    let dofs = fem_solver::DofMap::from_analysis(model.mesh.nodes.len(), model.analysis);
    let mut bc = BoundaryConditions::default();
    let mut loaded = 0;
    for (index, node) in model.mesh.nodes.iter().enumerate() {
        let id = NodeId(index as u32);
        if node.position[0].abs() < 1e-12 {
            for component in 0..3 {
                bc.set_prescribed(dofs.dof(id, component), 0.0);
            }
        }
        if (node.position[0] - 2.0).abs() < 1e-12 && (node.position[2] - 1.0).abs() < 1e-12 {
            loaded += 1;
        }
    }
    for (index, node) in model.mesh.nodes.iter().enumerate() {
        if (node.position[0] - 2.0).abs() < 1e-12 && (node.position[2] - 1.0).abs() < 1e-12 {
            let id = NodeId(index as u32);
            bc.set_force(dofs.dof(id, 1), -10.0 / loaded as f64);
        }
    }

    let result = solve(&model, &bc).unwrap();
    assert!(result.max_displacement > 0.0);
    assert!(result.max_residual < 1e-6);
    let total_y: f64 = (0..model.mesh.nodes.len())
        .map(|i| result.reactions[i * 3 + 1])
        .sum();
    assert!((total_y - 10.0).abs() < 1e-6);
}

#[test]
fn quad4_uniform_strain_patch_test_matches_isotropic_constitutive_matrix() {
    let model = uniform(fem_meshgen::unit_quad4(), Material::isotropic(1000.0, 0.25));
    let strain = [0.01, -0.005, 0.003];
    let mut bc = BoundaryConditions::default();
    for (index, node) in model.mesh.nodes.iter().enumerate() {
        let x = node.position[0];
        let y = node.position[1];
        let ux = strain[0] * x + 0.5 * strain[2] * y;
        let uy = 0.5 * strain[2] * x + strain[1] * y;
        bc.set_prescribed(fem_solver::DofId(index as u32 * 2), ux);
        bc.set_prescribed(fem_solver::DofId(index as u32 * 2 + 1), uy);
    }

    let result = solve(&model, &bc).unwrap();
    assert_eq!(result.stresses[0].samples.len(), 4);
    let d = model.materials[0].d_matrix_plane(model.analysis.plane_model().unwrap());
    let expected = d * nalgebra::Vector3::from_column_slice(&strain);
    for sample in &result.stresses[0].samples {
        let actual = [sample.stress[0], sample.stress[1], sample.stress[3]];
        for component in 0..3 {
            assert!((actual[component] - expected[component]).abs() < 1e-9);
        }
    }
}

#[test]
fn quad4_bilinear_displacement_recovers_varying_stress() {
    let model = uniform(fem_meshgen::unit_quad4(), Material::isotropic(1000.0, 0.25));
    let mut bc = BoundaryConditions::default();
    for (index, node) in model.mesh.nodes.iter().enumerate() {
        let x = node.position[0];
        let y = node.position[1];
        // u_x = 0.01 * x * y is represented exactly by the bilinear element.
        bc.set_prescribed(fem_solver::DofId(index as u32 * 2), 0.01 * x * y);
        bc.set_prescribed(fem_solver::DofId(index as u32 * 2 + 1), 0.0);
    }

    let result = solve(&model, &bc).unwrap();
    assert_eq!(result.stresses[0].samples.len(), 4);
    let d = model.materials[0].d_matrix_plane(model.analysis.plane_model().unwrap());
    for sample in &result.stresses[0].samples {
        // On [0,1]^2 physical x = (xi + 1) / 2 and y = (eta + 1) / 2.
        let x = 0.5 * (sample.local[0] + 1.0);
        let y = 0.5 * (sample.local[1] + 1.0);
        let expected = d * nalgebra::Vector3::new(0.01 * y, 0.0, 0.01 * x);
        let actual = [sample.stress[0], sample.stress[1], sample.stress[3]];
        for component in 0..3 {
            assert!(
                (actual[component] - expected[component]).abs() < 1e-9,
                "local {:?} component {component}: got {}, expected {}",
                sample.local,
                actual[component],
                expected[component]
            );
        }
    }
}

#[test]
fn structured_quad4_cantilever_solves_and_balances_reactions() {
    let mesh = fem_meshgen::structured_rect_quad4(8, 2, 10.0, 2.0);
    let model = uniform(mesh, Material::isotropic(1000.0, 0.3));
    let mut bc = BoundaryConditions::default();
    let mut right = Vec::new();
    for (index, node) in model.mesh.nodes.iter().enumerate() {
        let id = NodeId(index as u32);
        if node.position[0].abs() < 1e-12 {
            bc.set_prescribed(fem_solver::DofId(id.0 * 2), 0.0);
            bc.set_prescribed(fem_solver::DofId(id.0 * 2 + 1), 0.0);
        } else if (node.position[0] - 10.0).abs() < 1e-12 {
            right.push(id);
        }
    }
    for &node in &right {
        bc.set_force(
            fem_solver::DofId(node.0 * 2 + 1),
            -10.0 / right.len() as f64,
        );
    }

    let result = solve(&model, &bc).unwrap();
    assert!(result.max_displacement > 0.0);
    assert!(result.max_residual < 1e-8);
    for stress in &result.stresses {
        assert_eq!(stress.samples.len(), 4);
    }
    let total_y: f64 = (0..model.mesh.nodes.len())
        .map(|i| result.reactions[i * 2 + 1])
        .sum();
    assert!((total_y - 10.0).abs() < 1e-8);
}

#[test]
fn quad4_rejects_analysis_mismatch() {
    let model = Model::uniform(
        fem_meshgen::unit_quad4(),
        Analysis::Solid3D,
        Material::default(),
    );
    assert!(matches!(
        solve(&model, &BoundaryConditions::default()).unwrap_err(),
        fem_solver::FemError::AnalysisMismatch(_)
    ));
}

#[test]
fn hex8_uniform_strain_patch_test_matches_isotropic_constitutive_matrix() {
    let model = tet4_model(fem_meshgen::unit_hex8(), Material::isotropic(1000.0, 0.25));
    let strain = [0.01, -0.005, 0.002, 0.003, -0.001, 0.004];
    let mut bc = BoundaryConditions::default();
    let dofs = fem_solver::DofMap::from_analysis(model.mesh.nodes.len(), model.analysis);
    for (index, node) in model.mesh.nodes.iter().enumerate() {
        let p = node.position;
        let ux = strain[0] * p[0] + 0.5 * strain[3] * p[1] + 0.5 * strain[5] * p[2];
        let uy = 0.5 * strain[3] * p[0] + strain[1] * p[1] + 0.5 * strain[4] * p[2];
        let uz = 0.5 * strain[5] * p[0] + 0.5 * strain[4] * p[1] + strain[2] * p[2];
        let id = NodeId(index as u32);
        bc.set_prescribed(dofs.dof(id, 0), ux);
        bc.set_prescribed(dofs.dof(id, 1), uy);
        bc.set_prescribed(dofs.dof(id, 2), uz);
    }

    let result = solve(&model, &bc).unwrap();
    assert_eq!(result.stresses[0].samples.len(), 8);
    let d = model.materials[0].d_matrix_solid().unwrap();
    let expected = d * nalgebra::Vector6::from_column_slice(&strain);
    for sample in &result.stresses[0].samples {
        for component in 0..6 {
            assert!(
                (sample.stress[component] - expected[component]).abs() < 1e-8,
                "local {:?} component {component}: got {}, expected {}",
                sample.local,
                sample.stress[component],
                expected[component]
            );
        }
    }
}

#[test]
fn hex8_rigid_body_modes_have_zero_stress_and_symmetric_stiffness() {
    let model = tet4_model(fem_meshgen::unit_hex8(), Material::isotropic(1000.0, 0.25));
    let kernel = fem_solver::element::Hex8Kernel::new(
        0,
        model
            .mesh
            .element_coords(&model.mesh.elements[0])
            .try_into()
            .unwrap(),
        &model.materials[0],
        Analysis::Solid3D,
    )
    .unwrap();
    let k = kernel.stiffness().unwrap();
    for row in 0..24 {
        for col in 0..24 {
            assert!((k[(row, col)] - k[(col, row)]).abs() < 1e-10);
        }
    }

    let mut bc = BoundaryConditions::default();
    let dofs = fem_solver::DofMap::from_analysis(model.mesh.nodes.len(), model.analysis);
    for (index, node) in model.mesh.nodes.iter().enumerate() {
        let id = NodeId(index as u32);
        let p = node.position;
        // Rigid rotation about z plus translation.
        bc.set_prescribed(dofs.dof(id, 0), 1.0 - p[1]);
        bc.set_prescribed(dofs.dof(id, 1), 2.0 + p[0]);
        bc.set_prescribed(dofs.dof(id, 2), -3.0);
    }
    let result = solve(&model, &bc).unwrap();
    assert!(result.max_von_mises() < 1e-9);
}

#[test]
fn structured_hex8_box_solves_cantilever_and_balances_reactions() {
    let mesh = fem_meshgen::structured_box_hex8(4, 2, 1, [4.0, 2.0, 1.0]);
    let model = tet4_model(mesh, Material::isotropic(1000.0, 0.3));
    let dofs = fem_solver::DofMap::from_analysis(model.mesh.nodes.len(), model.analysis);
    let mut bc = BoundaryConditions::default();
    let mut loaded = 0;
    for (index, node) in model.mesh.nodes.iter().enumerate() {
        let id = NodeId(index as u32);
        if node.position[0].abs() < 1e-12 {
            for component in 0..3 {
                bc.set_prescribed(dofs.dof(id, component), 0.0);
            }
        }
        if (node.position[0] - 4.0).abs() < 1e-12 && (node.position[2] - 1.0).abs() < 1e-12 {
            loaded += 1;
        }
    }
    for (index, node) in model.mesh.nodes.iter().enumerate() {
        if (node.position[0] - 4.0).abs() < 1e-12 && (node.position[2] - 1.0).abs() < 1e-12 {
            let id = NodeId(index as u32);
            bc.set_force(dofs.dof(id, 1), -10.0 / loaded as f64);
        }
    }

    let result = solve(&model, &bc).unwrap();
    assert_eq!(result.dofs_per_node, 3);
    assert!(result.max_displacement > 0.0);
    assert!(result.max_residual < 1e-7);
    for stress in &result.stresses {
        assert_eq!(stress.samples.len(), 8);
    }
    let total_y: f64 = (0..model.mesh.nodes.len())
        .map(|i| result.reactions[i * 3 + 1])
        .sum();
    assert!((total_y - 10.0).abs() < 1e-7);
}

#[test]
fn hex8_rejects_analysis_mismatch() {
    let model = Model::uniform(
        fem_meshgen::unit_hex8(),
        PlaneModel::PlaneStress,
        Material::default(),
    );
    assert!(matches!(
        solve(&model, &BoundaryConditions::default()).unwrap_err(),
        fem_solver::FemError::AnalysisMismatch(_)
    ));
}

#[test]
fn quad8_uniform_strain_patch_test_matches_isotropic_constitutive_matrix() {
    let model = uniform(fem_meshgen::unit_quad8(), Material::isotropic(1000.0, 0.25));
    let strain = [0.01, -0.005, 0.003];
    let mut bc = BoundaryConditions::default();
    for (index, node) in model.mesh.nodes.iter().enumerate() {
        let x = node.position[0];
        let y = node.position[1];
        let ux = strain[0] * x + 0.5 * strain[2] * y;
        let uy = 0.5 * strain[2] * x + strain[1] * y;
        bc.set_prescribed(fem_solver::DofId(index as u32 * 2), ux);
        bc.set_prescribed(fem_solver::DofId(index as u32 * 2 + 1), uy);
    }

    let result = solve(&model, &bc).unwrap();
    assert_eq!(result.stresses[0].samples.len(), 8);
    let d = model.materials[0].d_matrix_plane(model.analysis.plane_model().unwrap());
    let expected = d * nalgebra::Vector3::from_column_slice(&strain);
    for sample in &result.stresses[0].samples {
        let actual = [sample.stress[0], sample.stress[1], sample.stress[3]];
        for component in 0..3 {
            assert!((actual[component] - expected[component]).abs() < 1e-9);
        }
    }
}

#[test]
fn quad8_quadratic_displacement_recovers_linear_stress() {
    let model = uniform(fem_meshgen::unit_quad8(), Material::isotropic(1000.0, 0.25));
    let mut bc = BoundaryConditions::default();
    for (index, node) in model.mesh.nodes.iter().enumerate() {
        let x = node.position[0];
        bc.set_prescribed(fem_solver::DofId(index as u32 * 2), 0.01 * x * x);
        bc.set_prescribed(fem_solver::DofId(index as u32 * 2 + 1), 0.0);
    }

    let result = solve(&model, &bc).unwrap();
    assert_eq!(result.stresses[0].samples.len(), 8);
    let d = model.materials[0].d_matrix_plane(model.analysis.plane_model().unwrap());
    for sample in &result.stresses[0].samples {
        let x = 0.5 * (sample.local[0] + 1.0);
        let expected = d * nalgebra::Vector3::new(0.02 * x, 0.0, 0.0);
        let actual = [sample.stress[0], sample.stress[1], sample.stress[3]];
        for component in 0..3 {
            assert!(
                (actual[component] - expected[component]).abs() < 1e-9,
                "local {:?} component {component}: got {}, expected {}",
                sample.local,
                actual[component],
                expected[component]
            );
        }
    }
}

#[test]
fn structured_quad8_cantilever_solves_and_balances_reactions() {
    let mesh = fem_meshgen::structured_rect_quad8(4, 2, 4.0, 2.0);
    let model = uniform(mesh, Material::isotropic(1000.0, 0.3));
    let mut bc = BoundaryConditions::default();
    let mut right = Vec::new();
    for (index, node) in model.mesh.nodes.iter().enumerate() {
        let id = NodeId(index as u32);
        if node.position[0].abs() < 1e-12 {
            bc.set_prescribed(fem_solver::DofId(id.0 * 2), 0.0);
            bc.set_prescribed(fem_solver::DofId(id.0 * 2 + 1), 0.0);
        } else if (node.position[0] - 4.0).abs() < 1e-12 && (node.position[1] - 1.0).abs() < 1e-12 {
            right.push(id);
        }
    }
    for &node in &right {
        bc.set_force(
            fem_solver::DofId(node.0 * 2 + 1),
            -10.0 / right.len() as f64,
        );
    }

    let result = solve(&model, &bc).unwrap();
    assert!(result.max_displacement > 0.0);
    assert!(result.max_residual < 1e-7);
    for stress in &result.stresses {
        assert_eq!(stress.samples.len(), 8);
    }
    let total_y: f64 = (0..model.mesh.nodes.len())
        .map(|i| result.reactions[i * 2 + 1])
        .sum();
    assert!((total_y - 10.0).abs() < 1e-7);
}

#[test]
fn quad8_rejects_analysis_mismatch() {
    let model = Model::uniform(
        fem_meshgen::unit_quad8(),
        Analysis::Solid3D,
        Material::default(),
    );
    assert!(matches!(
        solve(&model, &BoundaryConditions::default()).unwrap_err(),
        fem_solver::FemError::AnalysisMismatch(_)
    ));
}

#[test]
fn hex20_uniform_strain_patch_test_matches_isotropic_constitutive_matrix() {
    let model = tet4_model(fem_meshgen::unit_hex20(), Material::isotropic(1000.0, 0.25));
    let strain = [0.01, -0.005, 0.002, 0.003, -0.001, 0.004];
    let mut bc = BoundaryConditions::default();
    let dofs = fem_solver::DofMap::from_analysis(model.mesh.nodes.len(), model.analysis);
    for (index, node) in model.mesh.nodes.iter().enumerate() {
        let p = node.position;
        let ux = strain[0] * p[0] + 0.5 * strain[3] * p[1] + 0.5 * strain[5] * p[2];
        let uy = 0.5 * strain[3] * p[0] + strain[1] * p[1] + 0.5 * strain[4] * p[2];
        let uz = 0.5 * strain[5] * p[0] + 0.5 * strain[4] * p[1] + strain[2] * p[2];
        let id = NodeId(index as u32);
        bc.set_prescribed(dofs.dof(id, 0), ux);
        bc.set_prescribed(dofs.dof(id, 1), uy);
        bc.set_prescribed(dofs.dof(id, 2), uz);
    }

    let result = solve(&model, &bc).unwrap();
    assert_eq!(result.stresses[0].samples.len(), 20);
    let d = model.materials[0].d_matrix_solid().unwrap();
    let expected = d * nalgebra::Vector6::from_column_slice(&strain);
    for sample in &result.stresses[0].samples {
        for component in 0..6 {
            assert!(
                (sample.stress[component] - expected[component]).abs() < 1e-8,
                "local {:?} component {component}: got {}, expected {}",
                sample.local,
                sample.stress[component],
                expected[component]
            );
        }
    }
}

#[test]
fn hex20_quadratic_displacement_recovers_linear_stress() {
    let model = tet4_model(fem_meshgen::unit_hex20(), Material::isotropic(1000.0, 0.25));
    let mut bc = BoundaryConditions::default();
    let dofs = fem_solver::DofMap::from_analysis(model.mesh.nodes.len(), model.analysis);
    for (index, node) in model.mesh.nodes.iter().enumerate() {
        let id = NodeId(index as u32);
        bc.set_prescribed(dofs.dof(id, 0), 0.01 * node.position[0].powi(2));
        bc.set_prescribed(dofs.dof(id, 1), 0.0);
        bc.set_prescribed(dofs.dof(id, 2), 0.0);
    }

    let result = solve(&model, &bc).unwrap();
    assert_eq!(result.stresses[0].samples.len(), 20);
    let d = model.materials[0].d_matrix_solid().unwrap();
    for sample in &result.stresses[0].samples {
        let x = 0.5 * (sample.local[0] + 1.0);
        let expected = d * nalgebra::Vector6::new(0.02 * x, 0.0, 0.0, 0.0, 0.0, 0.0);
        for component in 0..6 {
            assert!(
                (sample.stress[component] - expected[component]).abs() < 1e-8,
                "local {:?} component {component}: got {}, expected {}",
                sample.local,
                sample.stress[component],
                expected[component]
            );
        }
    }
}

#[test]
fn hex20_rigid_body_modes_have_zero_stress_and_symmetric_stiffness() {
    let model = tet4_model(fem_meshgen::unit_hex20(), Material::isotropic(1000.0, 0.25));
    let kernel = fem_solver::element::Hex20Kernel::new(
        0,
        model
            .mesh
            .element_coords(&model.mesh.elements[0])
            .try_into()
            .unwrap(),
        &model.materials[0],
        Analysis::Solid3D,
    )
    .unwrap();
    let k = kernel.stiffness().unwrap();
    for row in 0..60 {
        for col in 0..60 {
            assert!((k[(row, col)] - k[(col, row)]).abs() < 1e-8);
        }
    }

    let mut bc = BoundaryConditions::default();
    let dofs = fem_solver::DofMap::from_analysis(model.mesh.nodes.len(), model.analysis);
    for (index, node) in model.mesh.nodes.iter().enumerate() {
        let id = NodeId(index as u32);
        let p = node.position;
        bc.set_prescribed(dofs.dof(id, 0), 1.0 - p[1]);
        bc.set_prescribed(dofs.dof(id, 1), 2.0 + p[0]);
        bc.set_prescribed(dofs.dof(id, 2), -3.0);
    }
    let result = solve(&model, &bc).unwrap();
    assert!(result.max_von_mises() < 1e-8);
}

#[test]
fn structured_hex20_box_solves_cantilever_and_balances_reactions() {
    let mesh = fem_meshgen::structured_box_hex20(2, 1, 1, [2.0, 1.0, 1.0]);
    let model = tet4_model(mesh, Material::isotropic(1000.0, 0.3));
    let dofs = fem_solver::DofMap::from_analysis(model.mesh.nodes.len(), model.analysis);
    let mut bc = BoundaryConditions::default();
    let mut loaded = 0;
    for (index, node) in model.mesh.nodes.iter().enumerate() {
        let id = NodeId(index as u32);
        if node.position[0].abs() < 1e-12 {
            for component in 0..3 {
                bc.set_prescribed(dofs.dof(id, component), 0.0);
            }
        }
        if (node.position[0] - 2.0).abs() < 1e-12 && (node.position[2] - 1.0).abs() < 1e-12 {
            loaded += 1;
        }
    }
    for (index, node) in model.mesh.nodes.iter().enumerate() {
        if (node.position[0] - 2.0).abs() < 1e-12 && (node.position[2] - 1.0).abs() < 1e-12 {
            let id = NodeId(index as u32);
            bc.set_force(dofs.dof(id, 1), -10.0 / loaded as f64);
        }
    }

    let result = solve(&model, &bc).unwrap();
    assert_eq!(result.dofs_per_node, 3);
    assert!(result.max_displacement > 0.0);
    assert!(result.max_residual < 1e-7);
    for stress in &result.stresses {
        assert_eq!(stress.samples.len(), 20);
    }
    let total_y: f64 = (0..model.mesh.nodes.len())
        .map(|i| result.reactions[i * 3 + 1])
        .sum();
    assert!((total_y - 10.0).abs() < 1e-7);
}

#[test]
fn hex20_rejects_analysis_mismatch() {
    let model = Model::uniform(
        fem_meshgen::unit_hex20(),
        PlaneModel::PlaneStress,
        Material::default(),
    );
    assert!(matches!(
        solve(&model, &BoundaryConditions::default()).unwrap_err(),
        fem_solver::FemError::AnalysisMismatch(_)
    ));
}

#[test]
fn mixed_linear_mesh_promotes_and_solves_as_mixed_quadratic() {
    let nodes = [
        [0.0, 0.0, 0.0],
        [1.0, 0.0, 0.0],
        [1.0, 1.0, 0.0],
        [0.0, 1.0, 0.0],
        [2.0, 0.0, 0.0],
    ]
    .map(|position| Node { position })
    .to_vec();
    let linear = Mesh {
        nodes,
        elements: vec![
            Element::Quad4([NodeId(0), NodeId(1), NodeId(2), NodeId(3)]),
            Element::Tri3([NodeId(1), NodeId(4), NodeId(2)]),
        ],
    };
    let mesh = linear.promote_to_quadratic().unwrap();
    let model = uniform(mesh, Material::isotropic(1000.0, 0.25));
    let strain = [0.01, -0.005, 0.003];
    let mut bc = BoundaryConditions::default();
    for (index, node) in model.mesh.nodes.iter().enumerate() {
        let x = node.position[0];
        let y = node.position[1];
        let ux = strain[0] * x + 0.5 * strain[2] * y;
        let uy = 0.5 * strain[2] * x + strain[1] * y;
        bc.set_prescribed(fem_solver::DofId(index as u32 * 2), ux);
        bc.set_prescribed(fem_solver::DofId(index as u32 * 2 + 1), uy);
    }

    let result = solve(&model, &bc).unwrap();
    let d = model.materials[0].d_matrix_plane(model.analysis.plane_model().unwrap());
    let expected = d * nalgebra::Vector3::from_column_slice(&strain);
    let mut sample_counts = Vec::new();
    for element_stress in &result.stresses {
        sample_counts.push(element_stress.samples.len());
        for sample in &element_stress.samples {
            let actual = [sample.stress[0], sample.stress[1], sample.stress[3]];
            for component in 0..3 {
                assert!((actual[component] - expected[component]).abs() < 1e-8);
            }
        }
    }
    sample_counts.sort_unstable();
    assert_eq!(sample_counts, vec![6, 8]);
}
