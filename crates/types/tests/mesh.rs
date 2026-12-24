use fem_types::{Element, Mesh, MeshError, Node, NodeId};

fn node(x: f64, y: f64) -> Node {
    Node {
        position: [x, y, 0.0],
    }
}

fn square_mesh() -> Mesh {
    Mesh {
        nodes: vec![
            node(0.0, 0.0),
            node(1.0, 0.0),
            node(1.0, 1.0),
            node(0.0, 1.0),
        ],
        elements: vec![
            Element::Tri3([NodeId(0), NodeId(1), NodeId(2)]),
            Element::Tri3([NodeId(0), NodeId(2), NodeId(3)]),
        ],
    }
}

#[test]
fn promotion_inserts_one_shared_midpoint_per_edge() {
    let mesh = square_mesh();
    mesh.validate().unwrap();
    let promoted = mesh.promote_to_tri6().unwrap();

    // 4 corners + 5 unique edges (4 boundary edges + 1 diagonal).
    assert_eq!(promoted.nodes.len(), 9);
    assert_eq!(promoted.elements.len(), 2);
    assert_eq!(promoted.count_kind(fem_types::ElementKind::Tri3), 0);
    assert_eq!(promoted.count_kind(fem_types::ElementKind::Tri6), 2);
    promoted.validate().unwrap();

    let Element::Tri6(first) = promoted.elements[0] else {
        panic!("expected Tri6");
    };
    let Element::Tri6(second) = promoted.elements[1] else {
        panic!("expected Tri6");
    };
    // Shared diagonal (0, 3) is the third edge of the first element and the
    // first edge of the second element; both must reference the same midpoint.
    assert_eq!(first[5], second[3]);
    let mid = promoted.node_position(first[5]);
    assert!((mid[0] - 0.5).abs() < 1e-15 && (mid[1] - 0.5).abs() < 1e-15);
}

#[test]
fn promotion_rejects_non_linear_meshes() {
    let mesh = square_mesh().promote_to_tri6().unwrap();
    assert_eq!(
        mesh.promote_to_tri6().unwrap_err(),
        MeshError::ExpectedLinearTriangle { element: 0 }
    );
}

#[test]
fn mixed_linear_and_quadratic_interface_is_rejected() {
    let mesh = Mesh {
        nodes: vec![
            node(0.0, 0.0),
            node(1.0, 0.0),
            node(1.0, 1.0),
            node(0.0, 1.0),
            node(0.5, 0.5),
            node(0.5, 1.0),
            node(0.0, 0.5),
        ],
        elements: vec![
            Element::Tri3([NodeId(0), NodeId(1), NodeId(2)]),
            Element::Tri6([
                NodeId(0),
                NodeId(2),
                NodeId(3),
                NodeId(4),
                NodeId(5),
                NodeId(6),
            ]),
        ],
    };
    assert_eq!(
        mesh.validate().unwrap_err(),
        MeshError::NonConformingEdge { element: 1 }
    );
}

#[test]
fn quadratic_neighbors_must_share_the_same_midside_node() {
    let mesh = Mesh {
        nodes: vec![
            node(0.0, 0.0),
            node(1.0, 0.0),
            node(1.0, 1.0),
            node(0.0, 1.0),
            node(0.5, 0.0),
            node(1.0, 0.5),
            node(0.5, 0.5),
            node(0.0, 0.5),
            // A duplicate midpoint at the same geometric position.
            node(0.5, 0.5),
            node(0.5, 1.0),
        ],
        elements: vec![
            Element::Tri6([
                NodeId(0),
                NodeId(1),
                NodeId(2),
                NodeId(4),
                NodeId(5),
                NodeId(6),
            ]),
            Element::Tri6([
                NodeId(0),
                NodeId(2),
                NodeId(3),
                NodeId(8),
                NodeId(9),
                NodeId(7),
            ]),
        ],
    };
    assert_eq!(
        mesh.validate().unwrap_err(),
        MeshError::NonConformingEdge { element: 1 }
    );
}

fn tetra_mesh() -> Mesh {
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
                position: [0.0, 0.0, 1.0],
            },
        ],
        elements: vec![Element::Tet4([NodeId(0), NodeId(1), NodeId(2), NodeId(3)])],
    }
}

#[test]
fn tet4_volume_and_orientation_are_validated() {
    let mesh = tetra_mesh();
    mesh.validate().unwrap();
    assert_eq!(mesh.dimension(), Some(3));
    let Element::Tet4(tet) = mesh.elements[0] else {
        panic!("expected Tet4");
    };
    let [a, b, c, d] = mesh.node_coords(&tet);
    assert!((fem_types::signed_volume6(a, b, c, d) - 1.0).abs() < 1e-15);

    // Reversed orientation is accepted by validation; the solver handles the
    // sign internally.
    let reversed = Mesh {
        nodes: mesh.nodes.clone(),
        elements: vec![Element::Tet4([NodeId(0), NodeId(2), NodeId(1), NodeId(3)])],
    };
    reversed.validate().unwrap();
}

#[test]
fn degenerate_tet4_and_mixed_dimension_meshes_are_rejected() {
    let mut mesh = tetra_mesh();
    mesh.nodes[3].position = [0.0, 0.0, 0.0];
    assert_eq!(
        mesh.validate().unwrap_err(),
        MeshError::DegenerateElement { element: 0 }
    );

    let mut mixed = square_mesh();
    mixed
        .elements
        .push(Element::Tet4([NodeId(0), NodeId(1), NodeId(2), NodeId(3)]));
    // The square nodes all lie in z=0, so the Tet4 would also be degenerate;
    // mixed dimensions are checked first and reported explicitly.
    assert_eq!(
        mixed.validate().unwrap_err(),
        MeshError::MixedDimensions { element: 2 }
    );
}

#[test]
fn tet10_promotion_inserts_one_shared_midpoint_per_edge() {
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
            Node {
                position: [1.0, 1.0, 1.0],
            },
        ],
        elements: vec![
            Element::Tet4([NodeId(0), NodeId(1), NodeId(2), NodeId(3)]),
            Element::Tet4([NodeId(1), NodeId(2), NodeId(3), NodeId(4)]),
        ],
    };
    mesh.validate().unwrap();
    let promoted = mesh.promote_to_tet10().unwrap();
    promoted.validate().unwrap();

    // 5 vertices + 9 unique edges (6 + 6 - 3 shared face edges).
    assert_eq!(promoted.nodes.len(), 14);
    assert_eq!(promoted.elements.len(), 2);
    assert_eq!(promoted.count_kind(fem_types::ElementKind::Tet4), 0);
    assert_eq!(promoted.count_kind(fem_types::ElementKind::Tet10), 2);

    let Element::Tet10(first) = promoted.elements[0] else {
        panic!("expected Tet10");
    };
    let Element::Tet10(second) = promoted.elements[1] else {
        panic!("expected Tet10");
    };
    // Local edge order: (0-1, 1-2, 2-0, 0-3, 1-3, 2-3).
    // Edges (1-2), (2-3), and (3-1) are shared by the two tetrahedra.
    assert_eq!(first[5], second[4]); // edge 1-2
    assert_eq!(first[9], second[5]); // edge 2-3
    assert_eq!(first[8], second[6]); // edge 1-3
    let mid = promoted.node_position(first[4]);
    assert!((mid[0] - 0.5).abs() < 1e-15);
    assert!(mid[1].abs() < 1e-15 && mid[2].abs() < 1e-15);
}

#[test]
fn tet10_promotion_rejects_non_linear_meshes() {
    assert_eq!(
        square_mesh().promote_to_tet10().unwrap_err(),
        MeshError::ExpectedLinearTetrahedron { element: 0 }
    );
    let promoted = tetra_mesh().promote_to_tet10().unwrap();
    assert_eq!(
        promoted.promote_to_tet10().unwrap_err(),
        MeshError::ExpectedLinearTetrahedron { element: 0 }
    );
}

#[test]
fn mixed_linear_and_quadratic_tetra_interface_is_rejected() {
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
            Node {
                position: [1.0, 1.0, 1.0],
            },
            // Midpoints of the shared face edges between the two elements.
            Node {
                position: [0.5, 0.5, 0.0],
            },
            Node {
                position: [0.0, 0.5, 0.5],
            },
            Node {
                position: [0.5, 0.0, 0.5],
            },
            // Remaining edge midpoints of the second tetrahedron.
            Node {
                position: [1.0, 0.5, 0.5],
            },
            Node {
                position: [0.5, 1.0, 0.5],
            },
            Node {
                position: [0.5, 0.5, 1.0],
            },
        ],
        elements: vec![
            Element::Tet4([NodeId(0), NodeId(1), NodeId(2), NodeId(3)]),
            Element::Tet10([
                NodeId(1),
                NodeId(2),
                NodeId(3),
                NodeId(4),
                NodeId(5),
                NodeId(6),
                NodeId(7),
                NodeId(8),
                NodeId(9),
                NodeId(10),
            ]),
        ],
    };
    // The quadratic element reuses face-edge midpoints that are absent from
    // the linear neighbor, so validation must reject the non-conforming edge.
    assert_eq!(
        mesh.validate().unwrap_err(),
        MeshError::NonConformingEdge { element: 1 }
    );
}

fn quad_mesh() -> Mesh {
    Mesh {
        nodes: vec![
            node(0.0, 0.0),
            node(1.0, 0.0),
            node(1.0, 1.0),
            node(0.0, 1.0),
        ],
        elements: vec![Element::Quad4([NodeId(0), NodeId(1), NodeId(2), NodeId(3)])],
    }
}

#[test]
fn quad4_validation_accepts_clockwise_and_rejects_bow_tie() {
    let mesh = quad_mesh();
    mesh.validate().unwrap();
    assert_eq!(mesh.dimension(), Some(2));
    assert_eq!(mesh.elements[0].edges().len(), 4);

    let reversed = Mesh {
        nodes: mesh.nodes.clone(),
        elements: vec![Element::Quad4([NodeId(0), NodeId(3), NodeId(2), NodeId(1)])],
    };
    reversed.validate().unwrap();

    let mut bow_tie = mesh.clone();
    bow_tie.nodes[2].position = [0.0, 1.0, 0.0];
    bow_tie.nodes[3].position = [1.0, 1.0, 0.0];
    assert_eq!(
        bow_tie.validate().unwrap_err(),
        MeshError::DegenerateElement { element: 0 }
    );
}

fn hex_mesh() -> Mesh {
    let positions = [
        [0.0, 0.0, 0.0],
        [1.0, 0.0, 0.0],
        [1.0, 1.0, 0.0],
        [0.0, 1.0, 0.0],
        [0.0, 0.0, 1.0],
        [1.0, 0.0, 1.0],
        [1.0, 1.0, 1.0],
        [0.0, 1.0, 1.0],
    ];
    Mesh {
        nodes: positions.map(|position| Node { position }).to_vec(),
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
    }
}

#[test]
fn hex8_validation_accepts_reversed_orientation_and_rejects_collapse() {
    let mesh = hex_mesh();
    mesh.validate().unwrap();
    assert_eq!(mesh.dimension(), Some(3));
    assert_eq!(mesh.elements[0].edges().len(), 12);

    let reversed = Mesh {
        nodes: mesh.nodes.clone(),
        elements: vec![Element::Hex8([
            NodeId(0),
            NodeId(3),
            NodeId(2),
            NodeId(1),
            NodeId(4),
            NodeId(7),
            NodeId(6),
            NodeId(5),
        ])],
    };
    reversed.validate().unwrap();

    let mut collapsed = mesh;
    collapsed.nodes[6].position = [1.0, 1.0, 0.0];
    assert_eq!(
        collapsed.validate().unwrap_err(),
        MeshError::DegenerateElement { element: 0 }
    );
}

#[test]
fn quad4_and_tet4_mixed_dimension_is_rejected() {
    let mut mesh = quad_mesh();
    mesh.elements
        .push(Element::Tet4([NodeId(0), NodeId(1), NodeId(2), NodeId(3)]));
    assert_eq!(
        mesh.validate().unwrap_err(),
        MeshError::MixedDimensions { element: 1 }
    );
}

#[test]
fn quad8_promotion_inserts_one_shared_midpoint_per_edge() {
    let mesh = Mesh {
        nodes: vec![
            node(0.0, 0.0),
            node(1.0, 0.0),
            node(2.0, 0.0),
            node(2.0, 1.0),
            node(1.0, 1.0),
            node(0.0, 1.0),
        ],
        elements: vec![
            Element::Quad4([NodeId(0), NodeId(1), NodeId(4), NodeId(5)]),
            Element::Quad4([NodeId(1), NodeId(2), NodeId(3), NodeId(4)]),
        ],
    };
    mesh.validate().unwrap();
    let promoted = mesh.promote_to_quad8().unwrap();
    promoted.validate().unwrap();

    // 6 vertices + 7 unique edges (8 per element minus one shared edge).
    assert_eq!(promoted.nodes.len(), 13);
    assert_eq!(promoted.elements.len(), 2);
    assert_eq!(promoted.count_kind(fem_types::ElementKind::Quad4), 0);
    assert_eq!(promoted.count_kind(fem_types::ElementKind::Quad8), 2);

    let Element::Quad8(first) = promoted.elements[0] else {
        panic!("expected Quad8");
    };
    let Element::Quad8(second) = promoted.elements[1] else {
        panic!("expected Quad8");
    };
    // Shared edge is first element edge 1 (1-4) and second element edge 3 (4-1).
    assert_eq!(first[5], second[7]);
    let mid = promoted.node_position(first[5]);
    assert!((mid[0] - 1.0).abs() < 1e-15 && (mid[1] - 0.5).abs() < 1e-15);

    assert_eq!(
        promoted.promote_to_quad8().unwrap_err(),
        MeshError::ExpectedLinearQuadrilateral { element: 0 }
    );
    assert_eq!(
        square_mesh().promote_to_quad8().unwrap_err(),
        MeshError::ExpectedLinearQuadrilateral { element: 0 }
    );
}

#[test]
fn hex20_promotion_inserts_one_shared_midpoint_per_edge() {
    let mesh = hex_mesh();
    mesh.validate().unwrap();
    let promoted = mesh.promote_to_hex20().unwrap();
    promoted.validate().unwrap();

    // 8 vertices + 12 unique edges.
    assert_eq!(promoted.nodes.len(), 20);
    assert_eq!(promoted.elements.len(), 1);
    assert_eq!(promoted.count_kind(fem_types::ElementKind::Hex8), 0);
    assert_eq!(promoted.count_kind(fem_types::ElementKind::Hex20), 1);

    let Element::Hex20(hex) = promoted.elements[0] else {
        panic!("expected Hex20");
    };
    // First edge midpoint (0-1) is at (0.5, 0, 0).
    let mid = promoted.node_position(hex[8]);
    assert!((mid[0] - 0.5).abs() < 1e-15 && mid[1].abs() < 1e-15 && mid[2].abs() < 1e-15);

    assert_eq!(
        promoted.promote_to_hex20().unwrap_err(),
        MeshError::ExpectedLinearHexahedron { element: 0 }
    );
    assert_eq!(
        tetra_mesh().promote_to_hex20().unwrap_err(),
        MeshError::ExpectedLinearHexahedron { element: 0 }
    );
}

fn mixed_linear_2d_mesh() -> Mesh {
    let positions = [
        [0.0, 0.0, 0.0],
        [1.0, 0.0, 0.0],
        [1.0, 1.0, 0.0],
        [0.0, 1.0, 0.0],
        [2.0, 0.0, 0.0],
    ];
    Mesh {
        nodes: positions.map(|position| Node { position }).to_vec(),
        elements: vec![
            Element::Quad4([NodeId(0), NodeId(1), NodeId(2), NodeId(3)]),
            Element::Tri3([NodeId(1), NodeId(4), NodeId(2)]),
        ],
    }
}

#[test]
fn mixed_2d_linear_elements_promote_together_and_share_midpoints() {
    let mesh = mixed_linear_2d_mesh();
    mesh.validate().unwrap();
    let promoted = mesh.promote_to_quadratic().unwrap();
    promoted.validate().unwrap();

    assert_eq!(promoted.count_kind(fem_types::ElementKind::Quad4), 0);
    assert_eq!(promoted.count_kind(fem_types::ElementKind::Tri3), 0);
    assert_eq!(promoted.count_kind(fem_types::ElementKind::Quad8), 1);
    assert_eq!(promoted.count_kind(fem_types::ElementKind::Tri6), 1);
    // 5 vertices + 6 unique edges (4 quad + 3 triangle - 1 shared edge).
    assert_eq!(promoted.nodes.len(), 11);

    let Element::Quad8(quad) = promoted.elements[0] else {
        panic!("expected Quad8");
    };
    let Element::Tri6(tri) = promoted.elements[1] else {
        panic!("expected Tri6");
    };
    // Quad edge 1-2 and triangle edge 2-1 share the same midpoint node.
    assert_eq!(quad[5], tri[5]);
    assert_eq!(
        promoted.promote_to_quadratic().unwrap_err(),
        MeshError::ExpectedLinearElement { element: 0 }
    );

    assert_eq!(mesh.promote_linear_to_quadratic().unwrap(), promoted);
}

fn mixed_linear_3d_mesh() -> Mesh {
    let positions = [
        [0.0, 0.0, 0.0],
        [1.0, 0.0, 0.0],
        [1.0, 1.0, 0.0],
        [0.0, 1.0, 0.0],
        [0.0, 0.0, 1.0],
        [1.0, 0.0, 1.0],
        [1.0, 1.0, 1.0],
        [0.0, 1.0, 1.0],
        [2.0, 0.0, 0.0],
        [3.0, 0.0, 0.0],
        [2.0, 1.0, 0.0],
        [2.0, 0.0, 1.0],
    ];
    Mesh {
        nodes: positions.map(|position| Node { position }).to_vec(),
        elements: vec![
            Element::Hex8([
                NodeId(0),
                NodeId(1),
                NodeId(2),
                NodeId(3),
                NodeId(4),
                NodeId(5),
                NodeId(6),
                NodeId(7),
            ]),
            Element::Tet4([NodeId(8), NodeId(9), NodeId(10), NodeId(11)]),
        ],
    }
}

#[test]
fn mixed_3d_linear_elements_promote_together() {
    let mesh = mixed_linear_3d_mesh();
    mesh.validate().unwrap();
    let promoted = mesh.promote_to_quadratic().unwrap();
    promoted.validate().unwrap();

    assert_eq!(promoted.count_kind(fem_types::ElementKind::Hex20), 1);
    assert_eq!(promoted.count_kind(fem_types::ElementKind::Tet10), 1);
    assert_eq!(promoted.count_kind(fem_types::ElementKind::Hex8), 0);
    assert_eq!(promoted.count_kind(fem_types::ElementKind::Tet4), 0);
    // 12 vertices + 18 unique edges (12 hex + 6 tet).
    assert_eq!(promoted.nodes.len(), 30);

    assert!(matches!(promoted.elements[0], Element::Hex20(_)));
    assert!(matches!(promoted.elements[1], Element::Tet10(_)));
    assert_eq!(
        promoted.promote_to_quadratic().unwrap_err(),
        MeshError::ExpectedLinearElement { element: 0 }
    );
}

#[test]
fn combined_promotion_rejects_mixed_linear_and_quadratic_meshes() {
    let quadratic = quad_mesh().promote_to_quad8().unwrap();
    let mut mixed = quadratic.clone();
    mixed
        .nodes
        .extend_from_slice(&[node(3.0, 0.0), node(4.0, 0.0), node(3.0, 1.0)]);
    mixed.elements.push(Element::Tri3([
        NodeId(mixed.nodes.len() as u32 - 3),
        NodeId(mixed.nodes.len() as u32 - 2),
        NodeId(mixed.nodes.len() as u32 - 1),
    ]));
    mixed.validate().unwrap();
    assert_eq!(
        mixed.promote_to_quadratic().unwrap_err(),
        MeshError::ExpectedLinearElement { element: 0 }
    );
}
