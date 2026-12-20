use fem_solver::{
    Analysis, BoundaryConditions, DofId, DofMap, FemError, Material, MaterialId, Model, Node,
    NodeId, PlaneModel, Section, SectionAssignment, SectionId, solve,
};
use fem_types::format::{self, Boundary, DofLink, DofRef, DofValue, Results};
use fem_types::{Element, Mesh};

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

fn encode(file: &format::File) -> Vec<u8> {
    let mut bytes = Vec::new();
    format::write(&mut bytes, file).unwrap();
    bytes
}

#[test]
fn mesh_file_roundtrip_solves() {
    let mesh = rectangle_mesh(2, 1, 2.0, 1.0);
    let model = Model::uniform(mesh, PlaneModel::PlaneStress, Material::default());
    let file = format::File::from_model(model);
    let loaded = format::read_bytes(&encode(&file)).unwrap();
    let loaded_model = loaded.model().unwrap().unwrap();

    loaded_model.mesh.validate().unwrap();
    loaded_model.validate_sections().unwrap();

    let mut bc = BoundaryConditions::default();
    for node in [NodeId(0), NodeId(3)] {
        bc.set_prescribed(DofId(node.0 * 2), 0.0);
        bc.set_prescribed(DofId(node.0 * 2 + 1), 0.0);
    }
    bc.set_force(DofId(5 * 2 + 1), -1.0);

    let result = solve(&loaded_model, &bc).unwrap();
    assert!(result.max_displacement > 0.0);

    let dofs = DofMap::from_analysis(loaded_model.mesh.nodes.len(), loaded_model.analysis);
    let result_file = format::File::from_model(loaded_model)
        .with_boundary(bc.to_file(&dofs))
        .with_results(Results::from_solve(&result));

    let decoded = format::read_bytes(&encode(&result_file)).unwrap();
    let decoded_model = decoded.model().unwrap().unwrap();
    let rebuilt = decoded
        .results
        .as_ref()
        .unwrap()
        .to_solve(&decoded_model)
        .unwrap();

    assert!((rebuilt.max_displacement - result.max_displacement).abs() < 1e-15);
    assert_eq!(rebuilt.stresses.len(), result.stresses.len());
    assert_eq!(
        decoded.boundary.map(|b| b.prescribed.len()),
        Some(bc.prescribed.len())
    );
}

#[test]
fn mesh_only_file_has_no_model() {
    let file = format::File::new(rectangle_mesh(1, 1, 1.0, 1.0));
    let decoded = format::read_bytes(&encode(&file)).unwrap();
    assert!(decoded.model().unwrap().is_none());
}

#[test]
fn per_element_assignment_roundtrip() {
    let mesh = rectangle_mesh(1, 1, 1.0, 1.0);
    let mut model = Model::uniform(
        mesh,
        PlaneModel::PlaneStrain,
        Material::isotropic(1000.0, 0.25),
    );
    model.materials.push(Material::isotropic(2000.0, 0.3));
    model.sections.push(Section {
        material: MaterialId(1),
        thickness: 2.0,
    });
    model.element_sections = SectionAssignment::PerElement(vec![SectionId(1), SectionId(0)]);

    let decoded = format::read_bytes(&encode(&format::File::from_model(model.clone()))).unwrap();
    assert_eq!(decoded.model().unwrap().unwrap(), model);
}

#[test]
fn rejects_malformed_model_sections() {
    let mut file = format::File::new(rectangle_mesh(1, 1, 1.0, 1.0));
    file.analysis = Some(Analysis::Plane(PlaneModel::PlaneStress));
    assert!(matches!(
        file.model().unwrap_err(),
        format::FormatError::InvalidModel(_)
    ));

    let mut file = format::File::from_model(Model::uniform(
        rectangle_mesh(1, 1, 1.0, 1.0),
        PlaneModel::PlaneStress,
        Material::default(),
    ));
    file.element_sections = Some(SectionAssignment::PerElement(vec![SectionId(0)]));
    assert!(matches!(
        file.model().unwrap_err(),
        format::FormatError::InvalidModel(_)
    ));

    file.element_sections = Some(SectionAssignment::Uniform(SectionId(3)));
    assert!(matches!(
        file.model().unwrap_err(),
        format::FormatError::InvalidModel(_)
    ));
}

#[test]
fn boundary_conditions_roundtrip() {
    let mut bc = BoundaryConditions::default();
    bc.set_prescribed(DofId(0), 1.5);
    bc.set_prescribed(DofId(3), 0.0);
    bc.set_force(DofId(5), -2.0);
    bc.add_link(DofId(7), DofId(1), 0.125);

    let dofs = DofMap::new(6, 2);
    let boundary = bc.to_file(&dofs);
    assert_eq!(boundary.prescribed.len(), 2);
    assert_eq!(boundary.forces.len(), 1);
    assert_eq!(boundary.links.len(), 1);

    let restored =
        BoundaryConditions::from_file(&boundary, 6, Analysis::Plane(PlaneModel::PlaneStress))
            .unwrap();
    assert_eq!(restored.prescribed, bc.prescribed);
    assert_eq!(restored.forces, bc.forces);
    assert_eq!(restored.links, bc.links);
}

#[test]
fn rejects_out_of_range_boundary_entries() {
    let bad_component = Boundary {
        prescribed: vec![DofValue {
            node: NodeId(0),
            component: 2,
            value: 1.0,
        }],
        forces: Vec::new(),
        links: Vec::new(),
    };
    assert!(matches!(
        BoundaryConditions::from_file(&bad_component, 6, Analysis::Plane(PlaneModel::PlaneStress))
            .unwrap_err(),
        FemError::InvalidInput(_)
    ));

    let bad_node = Boundary {
        prescribed: Vec::new(),
        forces: vec![DofValue {
            node: NodeId(99),
            component: 0,
            value: 1.0,
        }],
        links: Vec::new(),
    };
    assert!(matches!(
        BoundaryConditions::from_file(&bad_node, 6, Analysis::Plane(PlaneModel::PlaneStress))
            .unwrap_err(),
        FemError::InvalidInput(_)
    ));

    let bad_link = Boundary {
        prescribed: Vec::new(),
        forces: Vec::new(),
        links: vec![DofLink {
            slave: DofRef {
                node: NodeId(99),
                component: 0,
            },
            master: DofRef {
                node: NodeId(0),
                component: 0,
            },
            offset: 1.0,
        }],
    };
    assert!(matches!(
        BoundaryConditions::from_file(&bad_link, 6, Analysis::Plane(PlaneModel::PlaneStress))
            .unwrap_err(),
        FemError::InvalidInput(_)
    ));
}

#[test]
fn tet4_model_with_uz_boundary_and_results_roundtrips() {
    let mesh = fem_meshgen::structured_box_tet4(2, 1, 1, [2.0, 1.0, 1.0]);
    let model = Model::uniform(mesh, Analysis::Solid3D, Material::isotropic(1000.0, 0.3));
    let dofs = DofMap::from_analysis(model.mesh.nodes.len(), model.analysis);
    let mut bc = BoundaryConditions::default();
    let mut right = Vec::new();
    for (index, node) in model.mesh.nodes.iter().enumerate() {
        let id = NodeId(index as u32);
        if node.position[0].abs() < 1e-12 {
            for component in 0..3 {
                bc.set_prescribed(dofs.dof(id, component), 0.0);
            }
        }
        if (node.position[0] - 2.0).abs() < 1e-12 {
            right.push(id);
        }
    }
    for &id in &right {
        bc.set_force(dofs.dof(id, 2), -1.0 / right.len() as f64);
    }

    let result = solve(&model, &bc).unwrap();
    assert_eq!(result.dofs_per_node, 3);
    let file = format::File::from_model(model.clone())
        .with_boundary(bc.to_file(&dofs))
        .with_results(Results::from_solve(&result));
    let decoded = format::read_bytes(&encode(&file)).unwrap();
    let loaded_model = decoded.model().unwrap().unwrap();
    assert_eq!(loaded_model, model);
    let loaded_bc = BoundaryConditions::from_file(
        decoded.boundary.as_ref().unwrap(),
        loaded_model.mesh.nodes.len(),
        loaded_model.analysis,
    )
    .unwrap();
    assert_eq!(loaded_bc.prescribed, bc.prescribed);
    assert_eq!(loaded_bc.forces, bc.forces);
    assert_eq!(loaded_bc.links, bc.links);

    let rebuilt = decoded
        .results
        .as_ref()
        .unwrap()
        .to_solve(&loaded_model)
        .unwrap();
    assert_eq!(rebuilt.dofs_per_node, 3);
    assert!((rebuilt.max_displacement - result.max_displacement).abs() < 1e-15);
    assert!((rebuilt.max_von_mises() - result.max_von_mises()).abs() < 1e-12);

    let resolved_again = solve(&loaded_model, &loaded_bc).unwrap();
    assert!((resolved_again.max_displacement - result.max_displacement).abs() < 1e-12);
}

#[test]
fn tet10_model_and_results_roundtrip() {
    let mesh = fem_meshgen::structured_box_tet4(1, 1, 1, [1.0, 1.0, 1.0])
        .promote_to_tet10()
        .unwrap();
    let model = Model::uniform(mesh, Analysis::Solid3D, Material::isotropic(1000.0, 0.3));
    let dofs = DofMap::from_analysis(model.mesh.nodes.len(), model.analysis);
    let mut bc = BoundaryConditions::default();
    let mut loaded = 0;
    for (index, node) in model.mesh.nodes.iter().enumerate() {
        let id = NodeId(index as u32);
        if node.position[0].abs() < 1e-12 {
            for component in 0..3 {
                bc.set_prescribed(dofs.dof(id, component), 0.0);
            }
        }
        if (node.position[0] - 1.0).abs() < 1e-12 {
            loaded += 1;
        }
    }
    for (index, node) in model.mesh.nodes.iter().enumerate() {
        if (node.position[0] - 1.0).abs() < 1e-12 {
            let id = NodeId(index as u32);
            bc.set_force(dofs.dof(id, 1), -1.0 / loaded as f64);
        }
    }

    let result = solve(&model, &bc).unwrap();
    assert_eq!(result.stresses[0].samples.len(), 10);
    let file = format::File::from_model(model.clone())
        .with_boundary(bc.to_file(&dofs))
        .with_results(Results::from_solve(&result));
    let decoded = format::read_bytes(&encode(&file)).unwrap();
    let loaded_model = decoded.model().unwrap().unwrap();
    assert_eq!(loaded_model, model);
    assert_eq!(
        loaded_model.mesh.count_kind(fem_types::ElementKind::Tet10),
        6
    );

    let rebuilt = decoded
        .results
        .as_ref()
        .unwrap()
        .to_solve(&loaded_model)
        .unwrap();
    assert_eq!(rebuilt.stresses[0].samples.len(), 10);
    assert!((rebuilt.max_displacement - result.max_displacement).abs() < 1e-15);
    assert!((rebuilt.max_von_mises() - result.max_von_mises()).abs() < 1e-12);
}
