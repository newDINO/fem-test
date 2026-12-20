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
