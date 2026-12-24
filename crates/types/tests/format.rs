use fem_types::format::{self, Boundary, DofLink, DofRef, DofValue, File, FormatError, Results};
use fem_types::{
    Analysis, ElemId, Element, ElementStress, Material, MaterialId, Mesh, Model, Node, NodeId,
    PlaneModel, Section, SectionAssignment, SectionId, SolveResult, StressSample, StressValue,
    von_mises_stress,
};

fn triangle_mesh() -> Mesh {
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

fn triangle_model() -> Model {
    Model::uniform(
        triangle_mesh(),
        PlaneModel::PlaneStress,
        Material::isotropic(1000.0, 0.25),
    )
}

fn triangle_file() -> File {
    File::from_model(triangle_model())
}

fn encode(file: &File) -> Vec<u8> {
    let mut bytes = Vec::new();
    format::write(&mut bytes, file).unwrap();
    bytes
}

#[test]
fn to_bytes_matches_the_writer_api() {
    let file = triangle_file();
    let bytes = format::to_bytes(&file).unwrap();
    assert_eq!(bytes, encode(&file));
    assert_eq!(format::read_bytes(&bytes).unwrap(), file);
}

#[test]
fn payload_is_plain_messagepack() {
    let file = triangle_file();
    let bytes = encode(&file);

    // The file starts with a MessagePack map, not a binary magic header.
    assert_eq!(
        bytes[0] & 0xf0,
        0x80,
        "payload starts with a MessagePack map"
    );
    assert_ne!(&bytes[..4], b"FEMS");

    let decoded = format::read_bytes(&bytes).unwrap();
    assert_eq!(decoded, file);
    assert_eq!(decoded.version, format::VERSION);
}

#[test]
fn rejects_unknown_version() {
    let mut bytes = encode(&triangle_file());

    // `version` is the first map entry: map header, fixed string "version",
    // then the value (a positive fixint for the current version).
    assert_eq!(&bytes[1..9], b"\xa7version");
    assert_eq!(bytes[9], format::VERSION as u8);
    bytes[9] = 99;

    assert!(matches!(
        format::read_bytes(&bytes).unwrap_err(),
        FormatError::UnsupportedVersion {
            found: 99,
            expected: format::VERSION,
        }
    ));
}

#[test]
fn rejects_truncated_and_trailing_bytes() {
    let bytes = encode(&triangle_file());

    assert!(format::read_bytes(&bytes[..3]).is_err());

    let mut with_trailing = bytes.clone();
    with_trailing.push(0);
    assert!(matches!(
        format::read_bytes(&with_trailing).unwrap_err(),
        FormatError::TrailingBytes
    ));
}

#[test]
fn mesh_only_file_has_no_model() {
    let file = File::new(triangle_mesh());
    let decoded = format::read_bytes(&encode(&file)).unwrap();

    assert_eq!(decoded, file);
    assert!(decoded.model().unwrap().is_none());
}

#[test]
fn model_roundtrip_keeps_boundary_and_assignment() {
    let boundary = Boundary {
        prescribed: vec![
            DofValue {
                node: NodeId(0),
                component: 0,
                value: 0.0,
            },
            DofValue {
                node: NodeId(0),
                component: 1,
                value: 0.0,
            },
        ],
        forces: vec![DofValue {
            node: NodeId(2),
            component: 1,
            value: -12.5,
        }],
        links: vec![DofLink {
            slave: DofRef {
                node: NodeId(2),
                component: 0,
            },
            master: DofRef {
                node: NodeId(1),
                component: 0,
            },
            offset: 0.25,
        }],
    };

    let mut model = triangle_model();
    model.materials.push(Material::isotropic(2000.0, 0.3));
    model.sections.push(Section {
        material: MaterialId(1),
        thickness: 2.0,
    });
    model.element_sections = SectionAssignment::PerElement(vec![SectionId(1)]);

    let file = File::from_model(model.clone()).with_boundary(boundary.clone());
    let decoded = format::read_bytes(&encode(&file)).unwrap();

    assert_eq!(decoded.boundary, Some(boundary));
    assert_eq!(decoded.model().unwrap(), Some(model));
}

#[test]
fn anisotropic_material_roundtrip() {
    let mut model = triangle_model();
    model.materials[0] = Material::anisotropic(
        [
            [1000.0, 250.0, 100.0],
            [250.0, 800.0, 50.0],
            [100.0, 50.0, 300.0],
        ],
        PlaneModel::PlaneStrain,
        [0.1, 0.2, 0.3],
    );

    let decoded = format::read_bytes(&encode(&File::from_model(model.clone()))).unwrap();
    assert_eq!(decoded.model().unwrap(), Some(model));
}

#[test]
fn rejects_unknown_section_references() {
    let mut file = triangle_file();
    file.element_sections = Some(SectionAssignment::Uniform(SectionId(1)));
    assert!(matches!(
        file.model().unwrap_err(),
        FormatError::InvalidModel(_)
    ));

    let mut file = triangle_file();
    file.sections = vec![Section {
        material: MaterialId(1),
        thickness: 1.0,
    }];
    assert!(matches!(
        file.model().unwrap_err(),
        FormatError::InvalidModel(_)
    ));
}

#[test]
fn results_roundtrip_and_recompute_derived_values() {
    let model = triangle_model();
    let stress = [10.0, 20.0, 0.0, 30.0, 0.0, 0.0];
    let local = [1.0 / 3.0, 1.0 / 3.0, 0.0];
    let result = SolveResult {
        displacements: vec![0.0, 0.0, 0.001, 0.0, 0.0, -0.002],
        reactions: vec![1.0, 2.0, 0.0, 0.0, 0.0, 0.0],
        dofs_per_node: 2,
        stresses: vec![ElementStress {
            element: ElemId(0),
            samples: vec![StressSample {
                local,
                stress,
                von_mises: von_mises_stress(stress),
            }],
        }],
        max_displacement: 0.0025,
        max_residual: 1e-12,
    };

    let file = triangle_file().with_results(Results::from_solve(&result));
    let decoded = format::read_bytes(&encode(&file)).unwrap();
    let loaded = decoded.results.as_ref().unwrap();

    assert_eq!(loaded.displacements.len(), model.mesh.nodes.len());
    assert_eq!(loaded.stresses, vec![vec![StressValue { local, stress }]]);

    let rebuilt = loaded.to_solve(&model).unwrap();
    assert_eq!(rebuilt.stresses, result.stresses);
    assert!((rebuilt.max_displacement - 0.002).abs() < 1e-15);
    assert!((rebuilt.max_residual - 1e-12).abs() < 1e-20);
}

#[test]
fn to_solve_rejects_size_mismatch() {
    let results = Results {
        displacements: vec![[0.0, 0.0, 0.0]],
        reactions: None,
        stresses: vec![vec![StressValue {
            local: [1.0 / 3.0, 1.0 / 3.0, 0.0],
            stress: [0.0; 6],
        }]],
        max_residual: None,
    };

    assert!(matches!(
        results.to_solve(&triangle_model()).unwrap_err(),
        FormatError::InvalidResult(_)
    ));
}

#[test]
fn quadratic_mesh_and_stress_samples_roundtrip() {
    let mesh = triangle_mesh().promote_to_tri6().unwrap();
    let model = Model::uniform(
        mesh,
        PlaneModel::PlaneStrain,
        Material::anisotropic(
            [
                [1000.0, 250.0, 100.0],
                [250.0, 800.0, 50.0],
                [100.0, 50.0, 300.0],
            ],
            PlaneModel::PlaneStrain,
            [0.1, 0.2, 0.3],
        ),
    );
    let material = &model.materials[0];
    let locals = [
        [0.0, 0.0, 0.0],
        [1.0, 0.0, 0.0],
        [0.0, 1.0, 0.0],
        [0.5, 0.0, 0.0],
        [0.5, 0.5, 0.0],
        [0.0, 0.5, 0.0],
    ];
    let samples = locals
        .iter()
        .enumerate()
        .map(|(index, &local)| {
            let in_plane = [10.0 + index as f64, 20.0, 5.0];
            let sigma_z = material.sigma_z(model.analysis.plane_model().unwrap(), in_plane);
            let stress = [in_plane[0], in_plane[1], sigma_z, in_plane[2], 0.0, 0.0];
            StressSample {
                local,
                stress,
                von_mises: von_mises_stress(stress),
            }
        })
        .collect();
    let result = SolveResult {
        displacements: vec![0.0; model.mesh.nodes.len() * 2],
        reactions: vec![0.0; model.mesh.nodes.len() * 2],
        dofs_per_node: 2,
        stresses: vec![ElementStress {
            element: ElemId(0),
            samples,
        }],
        max_displacement: 0.0,
        max_residual: 0.0,
    };

    let file = File::from_model(model.clone()).with_results(Results::from_solve(&result));
    let decoded = format::read_bytes(&encode(&file)).unwrap();
    assert_eq!(decoded.model().unwrap().unwrap(), model);
    assert_eq!(
        decoded.results.as_ref().unwrap().stresses[0].len(),
        locals.len()
    );
    let rebuilt = decoded.results.as_ref().unwrap().to_solve(&model).unwrap();
    assert_eq!(rebuilt.stresses, result.stresses);
}

#[test]
fn solid_tet4_model_and_results_roundtrip() {
    let mesh = Mesh {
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
                position: [0.0, 0.0, 1.0],
            },
        ],
        elements: vec![Element::Tet4([NodeId(0), NodeId(1), NodeId(2), NodeId(3)])],
    };
    let model = Model::uniform(mesh, Analysis::Solid3D, Material::isotropic(1000.0, 0.25));
    let stress = [10.0, 20.0, 30.0, 1.0, 2.0, 3.0];
    let result = SolveResult {
        displacements: vec![0.1, 0.2, 0.3, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0],
        reactions: vec![0.0; 12],
        dofs_per_node: 3,
        stresses: vec![ElementStress {
            element: ElemId(0),
            samples: vec![StressSample {
                local: [0.25, 0.25, 0.25],
                stress,
                von_mises: von_mises_stress(stress),
            }],
        }],
        max_displacement: (0.1_f64.powi(2) + 0.2_f64.powi(2) + 0.3_f64.powi(2)).sqrt(),
        max_residual: 1e-12,
    };
    let file = File::from_model(model.clone()).with_results(Results::from_solve(&result));
    let decoded = format::read_bytes(&encode(&file)).unwrap();
    assert_eq!(decoded.model().unwrap().unwrap(), model);
    let loaded = decoded.results.as_ref().unwrap();
    assert_eq!(loaded.displacements[0], [0.1, 0.2, 0.3]);
    let rebuilt = loaded.to_solve(&model).unwrap();
    assert_eq!(rebuilt.dofs_per_node, 3);
    assert_eq!(rebuilt.stresses, result.stresses);
    assert!((rebuilt.max_displacement - result.max_displacement).abs() < 1e-15);
}

#[test]
fn quad4_and_hex8_meshes_roundtrip() {
    let quad = Mesh {
        nodes: vec![
            Node {
                position: [0.0, 0.0, 0.0],
            },
            Node {
                position: [1.0, 0.0, 0.0],
            },
            Node {
                position: [1.0, 1.0, 0.0],
            },
            Node {
                position: [0.0, 1.0, 0.0],
            },
        ],
        elements: vec![Element::Quad4([NodeId(0), NodeId(1), NodeId(2), NodeId(3)])],
    };
    let decoded = format::read_bytes(&encode(&File::new(quad.clone()))).unwrap();
    assert_eq!(decoded.mesh, quad);
    let quad8 = quad.promote_to_quad8().unwrap();
    let decoded = format::read_bytes(&encode(&File::new(quad8.clone()))).unwrap();
    assert_eq!(decoded.mesh, quad8);

    let hex = Mesh {
        nodes: [
            [0.0, 0.0, 0.0],
            [1.0, 0.0, 0.0],
            [1.0, 1.0, 0.0],
            [0.0, 1.0, 0.0],
            [0.0, 0.0, 1.0],
            [1.0, 0.0, 1.0],
            [1.0, 1.0, 1.0],
            [0.0, 1.0, 1.0],
        ]
        .map(|position| Node { position })
        .to_vec(),
        elements: vec![Element::Hex8([
            NodeId(0),
            NodeId(1),
            NodeId(2),
            NodeId(3),
            NodeId(4),
            NodeId(5),
            NodeId(6),
            NodeId(7),
        ])],
    };
    let decoded = format::read_bytes(&encode(&File::new(hex.clone()))).unwrap();
    assert_eq!(decoded.mesh, hex);
    let hex20 = hex.promote_to_hex20().unwrap();
    let decoded = format::read_bytes(&encode(&File::new(hex20.clone()))).unwrap();
    assert_eq!(decoded.mesh, hex20);
}
