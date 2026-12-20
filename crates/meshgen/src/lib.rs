//! Small procedural mesh generators that only depend on `fem-types`.
//!
//! The first generator is a structured box meshed into linear tetrahedra.
//! It gives the project a self-contained 3D example without an external
//! volume mesher or surface remeshing pipeline.

use fem_types::{Element, Mesh, Node, NodeId, signed_volume6};

/// Generate a structured box `[0, size[0]] x [0, size[1]] x [0, size[2]]`
/// with `nx * ny * nz` hexahedral cells, each split into six Kuhn tetrahedra.
///
/// Every cube uses the same diagonal direction and axis permutation order, so
/// neighbouring cells share face triangulations and the mesh is conforming.
pub fn structured_box_tet4(nx: usize, ny: usize, nz: usize, size: [f64; 3]) -> Mesh {
    if nx == 0 || ny == 0 || nz == 0 {
        return Mesh::default();
    }

    let mut nodes = Vec::with_capacity((nx + 1) * (ny + 1) * (nz + 1));
    for k in 0..=nz {
        for j in 0..=ny {
            for i in 0..=nx {
                nodes.push(Node {
                    position: [
                        size[0] * i as f64 / nx as f64,
                        size[1] * j as f64 / ny as f64,
                        size[2] * k as f64 / nz as f64,
                    ],
                });
            }
        }
    }

    let node = |i: usize, j: usize, k: usize| -> NodeId {
        NodeId(((k * (ny + 1) + j) * (nx + 1) + i) as u32)
    };

    // Six permutations of the three coordinate axes. Each tetrahedron is the
    // chain (0,0,0) -> +axis_a -> +axis_a+e_b -> (1,1,1).
    const PERMUTATIONS: [[usize; 3]; 6] = [
        [0, 1, 2],
        [0, 2, 1],
        [1, 0, 2],
        [1, 2, 0],
        [2, 0, 1],
        [2, 1, 0],
    ];

    let mut elements = Vec::with_capacity(nx * ny * nz * 6);
    for k in 0..nz {
        for j in 0..ny {
            for i in 0..nx {
                let corner = |bits: [usize; 3]| node(i + bits[0], j + bits[1], k + bits[2]);
                for permutation in PERMUTATIONS {
                    let mut steps = [0usize; 3];
                    let v0 = corner(steps);
                    steps[permutation[0]] += 1;
                    let v1 = corner(steps);
                    steps[permutation[1]] += 1;
                    let v2 = corner(steps);
                    steps[permutation[2]] += 1;
                    let v3 = corner(steps);

                    // Keep all tets positively oriented for consistent display
                    // and post-processing; odd axis permutations need a swap.
                    let mut tet = [v0, v1, v2, v3];
                    let p = |id: NodeId| nodes[id.index()].position;
                    if signed_volume6(p(tet[0]), p(tet[1]), p(tet[2]), p(tet[3])) < 0.0 {
                        tet.swap(1, 2);
                    }
                    elements.push(Element::Tet4(tet));
                }
            }
        }
    }

    Mesh { nodes, elements }
}

/// A single unit tetrahedron, useful for small solver tests and tutorials.
pub fn unit_tet4() -> Mesh {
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

#[cfg(test)]
mod tests {
    use super::*;
    use fem_types::signed_volume6;

    #[test]
    fn structured_box_is_conforming_and_has_the_expected_volume() {
        let mesh = structured_box_tet4(3, 2, 2, [3.0, 2.0, 2.0]);
        mesh.validate().unwrap();
        assert_eq!(mesh.nodes.len(), 4 * 3 * 3);
        assert_eq!(mesh.elements.len(), 3 * 2 * 2 * 6);

        let mut volume = 0.0;
        for element in &mesh.elements {
            let Element::Tet4(tet) = *element else {
                panic!("expected Tet4");
            };
            let [a, b, c, d] = mesh.node_coords(&tet);
            let v6 = signed_volume6(a, b, c, d);
            assert!(v6 > 0.0, "generator should keep positive orientation");
            volume += v6 / 6.0;
        }
        assert!((volume - 12.0).abs() < 1e-12);
    }

    #[test]
    fn empty_cell_count_produces_an_empty_mesh() {
        assert!(structured_box_tet4(0, 1, 1, [1.0; 3]).nodes.is_empty());
        assert!(structured_box_tet4(1, 1, 0, [1.0; 3]).elements.is_empty());
    }
}
