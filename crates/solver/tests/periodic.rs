use fem_solver::{
    Analysis, BoundaryConditions, DofId, DofMap, Element, Material, MaterialExt, Mesh, Model, Node,
    NodeId, PlaneModel, SolveResult, solve,
};
use fem_types::signed_area2;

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
    let node = |i: usize, j: usize| NodeId((j * (nx + 1) + i) as u32);
    let mut elements = Vec::new();
    for j in 0..ny {
        for i in 0..nx {
            let a = node(i, j);
            let b = node(i + 1, j);
            let c = node(i + 1, j + 1);
            let d = node(i, j + 1);
            elements.push(Element::Tri3([a, b, c]));
            elements.push(Element::Tri3([a, c, d]));
        }
    }
    Mesh { nodes, elements }
}

fn node(nx: usize, i: usize, j: usize) -> NodeId {
    NodeId((j * (nx + 1) + i) as u32)
}

/// Periodic links for a rectangular cell. The right boundary is a slave of the
/// left boundary and the top boundary is a slave of the bottom boundary.
/// Corners appear in both sets on purpose: the redundant relations must be
/// recognized as consistent by the constraint resolver.
fn periodic_bc(
    mesh: &Mesh,
    nx: usize,
    ny: usize,
    width: f64,
    height: f64,
    strain: [f64; 3],
) -> BoundaryConditions {
    let [exx, eyy, gxy] = strain;
    let exy = 0.5 * gxy;
    let dofs = DofMap::from_analysis(mesh.nodes.len(), Analysis::Plane(PlaneModel::PlaneStress));
    let mut bc = BoundaryConditions::default();

    for j in 0..=ny {
        let slave = node(nx, nx, j);
        let master = node(nx, 0, j);
        bc.add_link(dofs.dof(slave, 0), dofs.dof(master, 0), exx * width);
        bc.add_link(dofs.dof(slave, 1), dofs.dof(master, 1), exy * width);
    }

    for i in 0..=nx {
        let slave = node(nx, i, ny);
        let master = node(nx, i, 0);
        bc.add_link(dofs.dof(slave, 0), dofs.dof(master, 0), exy * height);
        bc.add_link(dofs.dof(slave, 1), dofs.dof(master, 1), eyy * height);
    }

    // Remove the remaining translation gauge. The origin is a corner, so its
    // affine displacement is zero for every macro strain.
    let origin = node(nx, 0, 0);
    bc.set_prescribed(dofs.dof(origin, 0), 0.0);
    bc.set_prescribed(dofs.dof(origin, 1), 0.0);

    bc
}

fn average_stress(model: &Model, result: &SolveResult) -> [f64; 3] {
    let mut total_area = 0.0;
    let mut average = [0.0; 3];

    for (index, element) in model.mesh.elements.iter().enumerate() {
        let Element::Tri3(triangle) = *element else {
            panic!("test mesh is linear");
        };
        let [a, b, c] = model.mesh.node_coords(&triangle);
        let a = [a[0], a[1]];
        let b = [b[0], b[1]];
        let c = [c[0], c[1]];
        let area = signed_area2(a, b, c).abs();
        total_area += area;
        let samples = &result.stresses[index].samples;
        let mapping = [0, 1, 3];
        for component in 0..3 {
            let mean = samples
                .iter()
                .map(|s| s.stress[mapping[component]])
                .sum::<f64>()
                / samples.len() as f64;
            average[component] += area * mean;
        }
    }

    for value in &mut average {
        *value /= total_area;
    }
    average
}

#[test]
fn periodic_patch_test_reproduces_uniform_strain() {
    let (nx, ny) = (4, 3);
    let (width, height) = (2.0, 1.0);
    let model = Model::uniform(
        rectangle_mesh(nx, ny, width, height),
        PlaneModel::PlaneStress,
        Material::isotropic(1000.0, 0.3),
    );
    let strain = [1e-3, -4e-4, 2e-4];
    let bc = periodic_bc(&model.mesh, nx, ny, width, height, strain);

    let result = solve(&model, &bc).unwrap();
    let d = model.materials[0].d_matrix_plane(model.analysis.plane_model().unwrap());
    let expected = d * nalgebra::Vector3::new(strain[0], strain[1], strain[2]);

    for stress in &result.stresses {
        let mapping = [0, 1, 3];
        for sample in &stress.samples {
            for component in 0..3 {
                let actual = sample.stress[mapping[component]];
                assert!(
                    (actual - expected[component]).abs() < 1e-9,
                    "element {} component {}: got {}, expected {}",
                    stress.element.0,
                    component,
                    actual,
                    expected[component]
                );
            }
        }
    }

    // The patch test should reproduce the macro strain element by element,
    // not only the resulting stress.
    let dofs = DofMap::from_analysis(model.mesh.nodes.len(), model.analysis);
    for (index, element) in model.mesh.elements.iter().enumerate() {
        let Element::Tri3(triangle) = *element else {
            panic!("test mesh is linear");
        };
        let kernel = fem_solver::element::Tri3Kernel::new(
            index,
            model.mesh.node_coords(&triangle),
            &model.materials[0],
            &model.sections[0],
            model.analysis,
        )
        .unwrap();
        let local = nalgebra::SVector::<f64, 6>::new(
            result.displacements[dofs.dof(triangle[0], 0).index()],
            result.displacements[dofs.dof(triangle[0], 1).index()],
            result.displacements[dofs.dof(triangle[1], 0).index()],
            result.displacements[dofs.dof(triangle[1], 1).index()],
            result.displacements[dofs.dof(triangle[2], 0).index()],
            result.displacements[dofs.dof(triangle[2], 1).index()],
        );
        let element_strain = kernel.b * local;
        for component in 0..3 {
            assert!(
                (element_strain[component] - strain[component]).abs() < 1e-12,
                "element {index} strain component {component}: got {}, expected {}",
                element_strain[component],
                strain[component]
            );
        }
    }

    assert!(
        result.max_residual < 1e-9,
        "residual {} is too large",
        result.max_residual
    );

    for link in &bc.links {
        let actual =
            result.displacements[link.slave.index()] - result.displacements[link.master.index()];
        assert!(
            (actual - link.offset).abs() < 1e-12,
            "link {:?} -> {:?}: got jump {actual}, expected {}",
            link.slave,
            link.master,
            link.offset
        );
    }
}

#[test]
fn homogeneous_periodic_cell_reproduces_d_matrix() {
    let (nx, ny) = (3, 2);
    let (width, height) = (2.0, 1.0);
    let model = Model::uniform(
        rectangle_mesh(nx, ny, width, height),
        PlaneModel::PlaneStress,
        Material::isotropic(1000.0, 0.3),
    );
    let d = model.materials[0].d_matrix_plane(model.analysis.plane_model().unwrap());

    let unit_strains = [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]];
    let mut effective = [[0.0; 3]; 3];

    for (column, strain) in unit_strains.iter().enumerate() {
        let bc = periodic_bc(&model.mesh, nx, ny, width, height, *strain);
        let result = solve(&model, &bc).unwrap();
        let average = average_stress(&model, &result);
        for row in 0..3 {
            effective[row][column] = average[row];
        }
    }

    for row in 0..3 {
        for column in 0..3 {
            let expected = d[(row, column)];
            assert!(
                (effective[row][column] - expected).abs() < 1e-7 * expected.abs().max(1.0),
                "C[{row}][{column}]: got {}, expected {expected}",
                effective[row][column]
            );
        }
    }
}

#[test]
fn periodic_boundary_survives_file_roundtrip() {
    let (nx, ny) = (2, 1);
    let (width, height) = (1.0, 1.0);
    let model = Model::uniform(
        rectangle_mesh(nx, ny, width, height),
        PlaneModel::PlaneStress,
        Material::isotropic(1000.0, 0.3),
    );
    let strain = [1e-3, 2e-4, 3e-5];
    let bc = periodic_bc(&model.mesh, nx, ny, width, height, strain);

    let dofs = DofMap::from_analysis(model.mesh.nodes.len(), model.analysis);
    let file = fem_types::format::File::from_model(model.clone()).with_boundary(bc.to_file(&dofs));
    let mut bytes = Vec::new();
    fem_types::format::write(&mut bytes, &file).unwrap();
    let decoded = fem_types::format::read_bytes(&bytes).unwrap();

    let loaded_model = decoded.model().unwrap().unwrap();
    let loaded_bc = BoundaryConditions::from_file(
        decoded.boundary.as_ref().unwrap(),
        loaded_model.mesh.nodes.len(),
        loaded_model.analysis,
    )
    .unwrap();
    assert_eq!(loaded_bc.links, bc.links);

    let result = solve(&loaded_model, &loaded_bc).unwrap();
    let d = loaded_model.materials[0].d_matrix_plane(loaded_model.analysis.plane_model().unwrap());
    let expected = d * nalgebra::Vector3::new(strain[0], strain[1], strain[2]);
    for stress in &result.stresses {
        for sample in &stress.samples {
            let mapping = [0, 1, 3];
            for component in 0..3 {
                assert!((sample.stress[mapping[component]] - expected[component]).abs() < 1e-9);
            }
        }
    }
}

#[test]
fn inconsistent_corner_offsets_are_rejected() {
    let (nx, ny) = (2, 2);
    let (width, height) = (1.0, 1.0);
    let model = Model::uniform(
        rectangle_mesh(nx, ny, width, height),
        PlaneModel::PlaneStress,
        Material::isotropic(1000.0, 0.3),
    );
    let mut bc = periodic_bc(&model.mesh, nx, ny, width, height, [1e-3, 2e-3, 3e-4]);

    // Break the cycle at the top-right corner: the x relation to the bottom
    // right corner must agree with the path through the other two corners.
    let top_right_x = DofId(node(nx, nx, ny).0 * 2);
    let bottom_right_x = DofId(node(nx, nx, 0).0 * 2);
    let link = bc
        .links
        .iter_mut()
        .find(|link| link.slave == top_right_x && link.master == bottom_right_x)
        .unwrap();
    link.offset += 1e-3;

    assert!(matches!(
        solve(&model, &bc).unwrap_err(),
        fem_solver::FemError::ConstraintConflict(_)
    ));
}

#[test]
fn chain_of_links_is_applied_by_the_solver() {
    let mesh = rectangle_mesh(2, 1, 2.0, 1.0);
    let model = Model::uniform(
        mesh,
        PlaneModel::PlaneStress,
        Material::isotropic(1000.0, 0.3),
    );
    let dofs = DofMap::from_analysis(model.mesh.nodes.len(), model.analysis);

    let mut bc = BoundaryConditions::default();
    // Node 1 follows node 0, node 2 follows node 1. Node 3 is the gauge.
    bc.add_link(dofs.dof(NodeId(1), 0), dofs.dof(NodeId(0), 0), 0.1);
    bc.add_link(dofs.dof(NodeId(2), 0), dofs.dof(NodeId(1), 0), 0.2);
    for node in [NodeId(0), NodeId(3), NodeId(4), NodeId(5)] {
        bc.set_prescribed(dofs.dof(node, 0), 0.0);
        bc.set_prescribed(dofs.dof(node, 1), 0.0);
    }

    let result = solve(&model, &bc).unwrap();
    let ux = |node: NodeId| result.displacements[dofs.dof(node, 0).index()];
    assert!((ux(NodeId(1)) - ux(NodeId(0)) - 0.1).abs() < 1e-12);
    assert!((ux(NodeId(2)) - ux(NodeId(1)) - 0.2).abs() < 1e-12);
}

fn periodic_bc_by_coords(
    mesh: &Mesh,
    width: f64,
    height: f64,
    strain: [f64; 3],
) -> BoundaryConditions {
    let [exx, eyy, gxy] = strain;
    let exy = 0.5 * gxy;
    let dofs = DofMap::from_analysis(mesh.nodes.len(), Analysis::Plane(PlaneModel::PlaneStress));
    let mut bc = BoundaryConditions::default();
    let tol = 1e-9;

    let find = |tx: f64, ty: f64| -> NodeId {
        mesh.nodes
            .iter()
            .position(|n| (n.position[0] - tx).abs() < tol && (n.position[1] - ty).abs() < tol)
            .map(|index| NodeId(index as u32))
            .unwrap_or_else(|| panic!("missing node at ({tx}, {ty})"))
    };

    for (index, node) in mesh.nodes.iter().enumerate() {
        let x = node.position[0];
        let y = node.position[1];
        let slave = NodeId(index as u32);
        if (x - width).abs() < tol {
            let master = find(0.0, y);
            bc.add_link(dofs.dof(slave, 0), dofs.dof(master, 0), exx * width);
            bc.add_link(dofs.dof(slave, 1), dofs.dof(master, 1), exy * width);
        }
        if (y - height).abs() < tol {
            let master = find(x, 0.0);
            bc.add_link(dofs.dof(slave, 0), dofs.dof(master, 0), exy * height);
            bc.add_link(dofs.dof(slave, 1), dofs.dof(master, 1), eyy * height);
        }
    }

    let origin = find(0.0, 0.0);
    bc.set_prescribed(dofs.dof(origin, 0), 0.0);
    bc.set_prescribed(dofs.dof(origin, 1), 0.0);
    bc
}

#[test]
fn tri6_periodic_patch_reproduces_uniform_strain() {
    let (width, height) = (2.0, 1.0);
    let mesh = rectangle_mesh(2, 1, width, height)
        .promote_to_tri6()
        .unwrap();
    let model = Model::uniform(
        mesh,
        PlaneModel::PlaneStress,
        Material::isotropic(1000.0, 0.3),
    );
    let strain = [1e-3, -4e-4, 2e-4];
    let bc = periodic_bc_by_coords(&model.mesh, width, height, strain);

    let result = solve(&model, &bc).unwrap();
    let d = model.materials[0].d_matrix_plane(model.analysis.plane_model().unwrap());
    let expected = d * nalgebra::Vector3::new(strain[0], strain[1], strain[2]);

    for stress in &result.stresses {
        assert_eq!(stress.samples.len(), 6);
        for sample in &stress.samples {
            let mapping = [0, 1, 3];
            for component in 0..3 {
                let actual = sample.stress[mapping[component]];
                assert!(
                    (actual - expected[component]).abs() < 1e-9,
                    "element {} component {component}: got {}, expected {}",
                    stress.element.0,
                    actual,
                    expected[component]
                );
            }
        }
    }

    let exy = 0.5 * strain[2];
    for (index, node) in model.mesh.nodes.iter().enumerate() {
        let x = node.position[0];
        let y = node.position[1];
        let ux = strain[0] * x + exy * y;
        let uy = exy * x + strain[1] * y;
        assert!((result.displacements[index * 2] - ux).abs() < 1e-10);
        assert!((result.displacements[index * 2 + 1] - uy).abs() < 1e-10);
    }
    assert!(result.max_residual < 1e-9);
}
