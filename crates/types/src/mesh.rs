use std::collections::BTreeMap;
use std::collections::BTreeSet;
use std::error::Error;
use std::fmt;

use serde::{Deserialize, Serialize};

/// Stable index of a node inside a [`Mesh`].
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, PartialOrd, Ord, Serialize, Deserialize)]
pub struct NodeId(pub u32);

impl NodeId {
    pub const fn index(self) -> usize {
        self.0 as usize
    }
}

/// Stable index of an element inside a [`Mesh`].
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, PartialOrd, Ord, Serialize, Deserialize)]
pub struct ElemId(pub u32);

impl ElemId {
    pub const fn index(self) -> usize {
        self.0 as usize
    }
}

#[derive(Clone, Copy, Debug, Default, PartialEq, Serialize, Deserialize)]
pub struct Node {
    pub position: [f64; 3],
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum ElementKind {
    Tri3,
    Tri6,
    Quad4,
    Quad8,
    Tet4,
    Tet10,
    Hex8,
    Hex20,
}

impl ElementKind {
    pub const fn dimension(self) -> usize {
        match self {
            Self::Tri3 | Self::Tri6 | Self::Quad4 | Self::Quad8 => 2,
            Self::Tet4 | Self::Tet10 | Self::Hex8 | Self::Hex20 => 3,
        }
    }
}

/// Local edge order shared by tetrahedral elements `(0-1, 1-2, 2-0, 0-3, 1-3, 2-3)`.
pub const TET_EDGES: [[usize; 2]; 6] = [[0, 1], [1, 2], [2, 0], [0, 3], [1, 3], [2, 3]];

/// The four triangular faces of a positively oriented tetrahedron, with
/// outward-facing node order. A negatively oriented element reverses each face.
pub const TET_FACES: [[usize; 3]; 4] = [[1, 2, 3], [0, 3, 2], [0, 1, 3], [0, 2, 1]];

/// Local edge order of a quadrilateral `(0-1, 1-2, 2-3, 3-0)`.
pub const QUAD_EDGES: [[usize; 2]; 4] = [[0, 1], [1, 2], [2, 3], [3, 0]];

/// Local edge order of a hexahedron: bottom cycle, top cycle, vertical edges.
pub const HEX_EDGES: [[usize; 2]; 12] = [
    [0, 1],
    [1, 2],
    [2, 3],
    [3, 0],
    [4, 5],
    [5, 6],
    [6, 7],
    [7, 4],
    [0, 4],
    [1, 5],
    [2, 6],
    [3, 7],
];

/// The six quadrilateral faces of a positively oriented hexahedron, with
/// outward-facing node order. A negatively oriented element reverses each face.
pub const HEX_FACES: [[usize; 4]; 6] = [
    [0, 3, 2, 1],
    [4, 5, 6, 7],
    [0, 1, 5, 4],
    [1, 2, 6, 5],
    [2, 3, 7, 6],
    [3, 0, 4, 7],
];

/// One finite element.
///
/// Node ordering for [`Element::Tri6`]: the first three nodes are the vertices
/// `(0, 1, 2)` and the last three nodes are the edge midpoints on edges
/// `(0-1, 1-2, 2-0)`.
///
/// Node ordering for [`Element::Quad4`]: four vertices `(0, 1, 2, 3)` in
/// boundary order (counter-clockwise or clockwise). The reference element is
/// `[-1, 1] x [-1, 1]` with local nodes `(-1,-1)`, `(1,-1)`, `(1,1)`,
/// `(-1,1)`.
///
/// Node ordering for [`Element::Quad8`]: the first four nodes are the Quad4
/// vertices and the last four nodes are the edge midpoints in [`QUAD_EDGES`]
/// order `(0-1, 1-2, 2-3, 3-0)`.
///
/// Node ordering for [`Element::Tet4`]: four vertices `(0, 1, 2, 3)`. A
/// positive signed volume is `dot(p1 - p0, cross(p2 - p0, p3 - p0)) > 0`.
///
/// Node ordering for [`Element::Tet10`]: the first four nodes are the vertices
/// `(0, 1, 2, 3)` and the last six nodes are the midpoints of the edges in
/// [`TET_EDGES`] order `(0-1, 1-2, 2-0, 0-3, 1-3, 2-3)`.
///
/// Node ordering for [`Element::Hex8`]: nodes `0..3` are the bottom face in
/// boundary order and nodes `4..7` are the corresponding top face vertices.
/// The reference element is `[-1, 1]^3` with local nodes `(±1, ±1, ±1)` in
/// that same order; the standard mapping has a positive Jacobian determinant.
///
/// Node ordering for [`Element::Hex20`]: the first eight nodes are the Hex8
/// vertices and the last twelve nodes are the edge midpoints in [`HEX_EDGES`]
/// order.
///
/// Elements are stored in a single ordered list so that [`ElemId`], section
/// assignments, results and rendering all share one index.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum Element {
    Tri3([NodeId; 3]),
    Tri6([NodeId; 6]),
    Quad4([NodeId; 4]),
    Quad8([NodeId; 8]),
    Tet4([NodeId; 4]),
    Tet10([NodeId; 10]),
    Hex8([NodeId; 8]),
    Hex20([NodeId; 20]),
}

impl Element {
    pub const fn kind(&self) -> ElementKind {
        match self {
            Self::Tri3(_) => ElementKind::Tri3,
            Self::Tri6(_) => ElementKind::Tri6,
            Self::Quad4(_) => ElementKind::Quad4,
            Self::Quad8(_) => ElementKind::Quad8,
            Self::Tet4(_) => ElementKind::Tet4,
            Self::Tet10(_) => ElementKind::Tet10,
            Self::Hex8(_) => ElementKind::Hex8,
            Self::Hex20(_) => ElementKind::Hex20,
        }
    }

    pub const fn dimension(&self) -> usize {
        self.kind().dimension()
    }

    pub const fn node_count(&self) -> usize {
        match self {
            Self::Tri3(_) => 3,
            Self::Tri6(_) => 6,
            Self::Quad4(_) => 4,
            Self::Quad8(_) => 8,
            Self::Tet4(_) => 4,
            Self::Tet10(_) => 10,
            Self::Hex8(_) => 8,
            Self::Hex20(_) => 20,
        }
    }

    pub fn nodes(&self) -> &[NodeId] {
        match self {
            Self::Tri3(nodes) => nodes,
            Self::Tri6(nodes) => nodes,
            Self::Quad4(nodes) => nodes,
            Self::Quad8(nodes) => nodes,
            Self::Tet4(nodes) => nodes,
            Self::Tet10(nodes) => nodes,
            Self::Hex8(nodes) => nodes,
            Self::Hex20(nodes) => nodes,
        }
    }

    /// Return the endpoint nodes and the optional midside node of each element
    /// edge. Linear elements have `None` midside nodes.
    pub fn edges(&self) -> Vec<([NodeId; 2], Option<NodeId>)> {
        match self {
            Self::Tri3(nodes) => vec![
                ([nodes[0], nodes[1]], None),
                ([nodes[1], nodes[2]], None),
                ([nodes[2], nodes[0]], None),
            ],
            Self::Tri6(nodes) => vec![
                ([nodes[0], nodes[1]], Some(nodes[3])),
                ([nodes[1], nodes[2]], Some(nodes[4])),
                ([nodes[2], nodes[0]], Some(nodes[5])),
            ],
            Self::Quad4(nodes) => QUAD_EDGES
                .iter()
                .map(|edge| ([nodes[edge[0]], nodes[edge[1]]], None))
                .collect(),
            Self::Quad8(nodes) => QUAD_EDGES
                .iter()
                .enumerate()
                .map(|(edge_index, edge)| {
                    (
                        [nodes[edge[0]], nodes[edge[1]]],
                        Some(nodes[4 + edge_index]),
                    )
                })
                .collect(),
            Self::Tet4(nodes) => TET_EDGES
                .iter()
                .map(|edge| ([nodes[edge[0]], nodes[edge[1]]], None))
                .collect(),
            Self::Tet10(nodes) => TET_EDGES
                .iter()
                .enumerate()
                .map(|(edge_index, edge)| {
                    (
                        [nodes[edge[0]], nodes[edge[1]]],
                        Some(nodes[4 + edge_index]),
                    )
                })
                .collect(),
            Self::Hex8(nodes) => HEX_EDGES
                .iter()
                .map(|edge| ([nodes[edge[0]], nodes[edge[1]]], None))
                .collect(),
            Self::Hex20(nodes) => HEX_EDGES
                .iter()
                .enumerate()
                .map(|(edge_index, edge)| {
                    (
                        [nodes[edge[0]], nodes[edge[1]]],
                        Some(nodes[8 + edge_index]),
                    )
                })
                .collect(),
        }
    }
}

#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
pub struct Mesh {
    pub nodes: Vec<Node>,
    pub elements: Vec<Element>,
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Bounds3 {
    pub min: [f64; 3],
    pub max: [f64; 3],
}

impl Bounds3 {
    pub fn size(self) -> [f64; 3] {
        [
            self.max[0] - self.min[0],
            self.max[1] - self.min[1],
            self.max[2] - self.min[2],
        ]
    }

    pub fn center(self) -> [f64; 3] {
        [
            0.5 * (self.min[0] + self.max[0]),
            0.5 * (self.min[1] + self.max[1]),
            0.5 * (self.min[2] + self.max[2]),
        ]
    }

    pub fn diagonal(self) -> f64 {
        let s = self.size();
        (s[0] * s[0] + s[1] * s[1] + s[2] * s[2]).sqrt()
    }
}

impl Mesh {
    pub fn node_position(&self, node: NodeId) -> [f64; 3] {
        self.nodes[node.index()].position
    }

    /// Coordinates of a fixed-size node list in local node order.
    pub fn node_coords<const N: usize>(&self, nodes: &[NodeId; N]) -> [[f64; 3]; N] {
        nodes.map(|node| self.node_position(node))
    }

    pub fn element_coords(&self, element: &Element) -> Vec<[f64; 3]> {
        element
            .nodes()
            .iter()
            .map(|&node| self.node_position(node))
            .collect()
    }

    pub fn count_kind(&self, kind: ElementKind) -> usize {
        self.elements.iter().filter(|e| e.kind() == kind).count()
    }

    /// The common element dimension, or `None` when the mesh is empty or
    /// mixes two- and three-dimensional elements.
    pub fn dimension(&self) -> Option<usize> {
        let first = self.elements.first()?.dimension();
        self.elements
            .iter()
            .all(|element| element.dimension() == first)
            .then_some(first)
    }

    pub fn bounds(&self) -> Option<Bounds3> {
        let first = self.nodes.first()?;
        let mut min = first.position;
        let mut max = min;
        for node in &self.nodes[1..] {
            for c in 0..3 {
                min[c] = min[c].min(node.position[c]);
                max[c] = max[c].max(node.position[c]);
            }
        }
        Some(Bounds3 { min, max })
    }

    /// All unique element edge segments, sorted for deterministic rendering.
    ///
    /// Quadratic triangles contribute two segments per edge (vertex-midpoint
    /// and midpoint-vertex), so curved edges are rendered as two straight
    /// pieces instead of a single chord.
    pub fn edges(&self) -> Vec<[NodeId; 2]> {
        let mut set = BTreeSet::new();
        let mut insert = |a: NodeId, b: NodeId| {
            let (i, j) = (a.0, b.0);
            set.insert((i.min(j), i.max(j)));
        };
        for element in &self.elements {
            for (vertices, midside) in element.edges() {
                match midside {
                    None => insert(vertices[0], vertices[1]),
                    Some(mid) => {
                        insert(vertices[0], mid);
                        insert(mid, vertices[1]);
                    }
                }
            }
        }
        set.into_iter()
            .map(|(a, b)| [NodeId(a), NodeId(b)])
            .collect()
    }

    /// Check topology and geometry: non-empty, finite coordinates, node
    /// indices in range, non-degenerate elements, uniform dimension and
    /// conforming edges.
    ///
    /// This is pure geometry, so it lives next to [`Mesh`] instead of in the
    /// solver. Importers and the solver can share it without a different
    /// validation path.
    pub fn validate(&self) -> Result<(), MeshError> {
        if self.nodes.is_empty() || self.elements.is_empty() {
            return Err(MeshError::Empty);
        }

        for node in &self.nodes {
            if !node.position.iter().all(|value| value.is_finite()) {
                return Err(MeshError::NonFiniteCoordinate);
            }
        }

        let diagonal = self.bounds().map_or(1.0, Bounds3::diagonal).max(1e-12);
        let area_tolerance = 1e-12 * diagonal * diagonal;
        let volume_tolerance = 1e-12 * diagonal * diagonal * diagonal;

        // Canonical vertex edge -> (first element, midside node if quadratic).
        let mut edge_topology: BTreeMap<(u32, u32), Option<NodeId>> = BTreeMap::new();
        let mut dimension: Option<usize> = None;

        for (index, element) in self.elements.iter().enumerate() {
            if let Some(expected) = dimension {
                if element.dimension() != expected {
                    return Err(MeshError::MixedDimensions { element: index });
                }
            } else {
                dimension = Some(element.dimension());
            }

            let nodes = element.nodes();
            if nodes.iter().any(|node| node.index() >= self.nodes.len()) {
                return Err(MeshError::NodeIndexOutOfRange { element: index });
            }
            for (i, a) in nodes.iter().enumerate() {
                if nodes[..i].iter().any(|b| a == b) {
                    return Err(MeshError::DegenerateElement { element: index });
                }
            }

            match element {
                Element::Tri3(tri) => {
                    let coords = self.node_coords(tri);
                    let a = [coords[0][0], coords[0][1]];
                    let b = [coords[1][0], coords[1][1]];
                    let c = [coords[2][0], coords[2][1]];
                    if signed_area2(a, b, c).abs() <= area_tolerance {
                        return Err(MeshError::DegenerateElement { element: index });
                    }
                }
                Element::Tri6(tri) => {
                    let coords = self.node_coords(tri);
                    let coords2 = coords.map(|p| [p[0], p[1]]);
                    if !valid_tri6_mapping(&coords2, area_tolerance) {
                        return Err(MeshError::DegenerateElement { element: index });
                    }
                }
                Element::Quad4(quad) => {
                    let coords = self.node_coords(quad);
                    let coords2 = coords.map(|p| [p[0], p[1]]);
                    if !valid_quad4_mapping(&coords2, area_tolerance) {
                        return Err(MeshError::DegenerateElement { element: index });
                    }
                }
                Element::Quad8(quad) => {
                    let coords = self.node_coords(quad);
                    let coords2 = coords.map(|p| [p[0], p[1]]);
                    if !valid_quad8_mapping(&coords2, area_tolerance) {
                        return Err(MeshError::DegenerateElement { element: index });
                    }
                }
                Element::Tet4(tet) => {
                    let [a, b, c, d] = self.node_coords(tet);
                    if signed_volume6(a, b, c, d).abs() <= volume_tolerance {
                        return Err(MeshError::DegenerateElement { element: index });
                    }
                }
                Element::Tet10(tet) => {
                    let coords = self.node_coords(tet);
                    if !valid_tet10_mapping(&coords, volume_tolerance) {
                        return Err(MeshError::DegenerateElement { element: index });
                    }
                }
                Element::Hex8(hex) => {
                    let coords = self.node_coords(hex);
                    if !valid_hex8_mapping(&coords, volume_tolerance) {
                        return Err(MeshError::DegenerateElement { element: index });
                    }
                }
                Element::Hex20(hex) => {
                    let coords = self.node_coords(hex);
                    if !valid_hex20_mapping(&coords, volume_tolerance) {
                        return Err(MeshError::DegenerateElement { element: index });
                    }
                }
            }

            for (vertices, midside) in element.edges() {
                let (i, j) = (vertices[0].0, vertices[1].0);
                let key = (i.min(j), i.max(j));
                if let Some(&existing) = edge_topology.get(&key) {
                    // Neighboring elements must agree on element order and on
                    // the actual midside node; otherwise the mesh has a crack
                    // or a non-conforming linear/quadratic interface.
                    if existing.is_some() != midside.is_some() || existing != midside {
                        return Err(MeshError::NonConformingEdge { element: index });
                    }
                } else {
                    edge_topology.insert(key, midside);
                }
            }
        }

        Ok(())
    }

    /// Promote a purely linear triangle mesh to straight-sided quadratic
    /// triangles by inserting one shared midpoint node per unique edge.
    pub fn promote_to_tri6(&self) -> Result<Mesh, MeshError> {
        self.validate()?;

        let mut nodes = self.nodes.clone();
        let mut midpoint_by_edge: BTreeMap<(u32, u32), NodeId> = BTreeMap::new();
        let mut elements = Vec::with_capacity(self.elements.len());

        for (index, element) in self.elements.iter().enumerate() {
            let Element::Tri3(tri) = element else {
                return Err(MeshError::ExpectedLinearTriangle { element: index });
            };

            let mut midside = [NodeId(0); 3];
            for edge in 0..3 {
                let a = tri[edge];
                let b = tri[(edge + 1) % 3];
                let key = (a.0.min(b.0), a.0.max(b.0));
                midside[edge] = *midpoint_by_edge.entry(key).or_insert_with(|| {
                    let pa = self.nodes[a.index()].position;
                    let pb = self.nodes[b.index()].position;
                    let id = NodeId(nodes.len() as u32);
                    nodes.push(Node {
                        position: [
                            0.5 * (pa[0] + pb[0]),
                            0.5 * (pa[1] + pb[1]),
                            0.5 * (pa[2] + pb[2]),
                        ],
                    });
                    id
                });
            }

            elements.push(Element::Tri6([
                tri[0], tri[1], tri[2], midside[0], midside[1], midside[2],
            ]));
        }

        let mesh = Mesh { nodes, elements };
        mesh.validate()?;
        Ok(mesh)
    }

    /// Promote a purely linear tetrahedral mesh to straight-sided quadratic
    /// tetrahedra by inserting one shared midpoint node per unique edge.
    pub fn promote_to_tet10(&self) -> Result<Mesh, MeshError> {
        self.validate()?;

        let mut nodes = self.nodes.clone();
        let mut midpoint_by_edge: BTreeMap<(u32, u32), NodeId> = BTreeMap::new();
        let mut elements = Vec::with_capacity(self.elements.len());

        for (index, element) in self.elements.iter().enumerate() {
            let Element::Tet4(tet) = element else {
                return Err(MeshError::ExpectedLinearTetrahedron { element: index });
            };

            let mut midside = [NodeId(0); 6];
            for (edge_index, [a_index, b_index]) in TET_EDGES.iter().enumerate() {
                let a = tet[*a_index];
                let b = tet[*b_index];
                let key = (a.0.min(b.0), a.0.max(b.0));
                midside[edge_index] = *midpoint_by_edge.entry(key).or_insert_with(|| {
                    let pa = self.nodes[a.index()].position;
                    let pb = self.nodes[b.index()].position;
                    let id = NodeId(nodes.len() as u32);
                    nodes.push(Node {
                        position: [
                            0.5 * (pa[0] + pb[0]),
                            0.5 * (pa[1] + pb[1]),
                            0.5 * (pa[2] + pb[2]),
                        ],
                    });
                    id
                });
            }

            elements.push(Element::Tet10([
                tet[0], tet[1], tet[2], tet[3], midside[0], midside[1], midside[2], midside[3],
                midside[4], midside[5],
            ]));
        }

        let mesh = Mesh { nodes, elements };
        mesh.validate()?;
        Ok(mesh)
    }

    /// Promote a purely linear quadrilateral mesh to straight-sided quadratic
    /// quadrilaterals by inserting one shared midpoint node per unique edge.
    pub fn promote_to_quad8(&self) -> Result<Mesh, MeshError> {
        self.validate()?;

        let mut nodes = self.nodes.clone();
        let mut midpoint_by_edge: BTreeMap<(u32, u32), NodeId> = BTreeMap::new();
        let mut elements = Vec::with_capacity(self.elements.len());

        for (index, element) in self.elements.iter().enumerate() {
            let Element::Quad4(quad) = element else {
                return Err(MeshError::ExpectedLinearQuadrilateral { element: index });
            };

            let mut midside = [NodeId(0); 4];
            for (edge_index, [a_index, b_index]) in QUAD_EDGES.iter().enumerate() {
                let a = quad[*a_index];
                let b = quad[*b_index];
                let key = (a.0.min(b.0), a.0.max(b.0));
                midside[edge_index] = *midpoint_by_edge.entry(key).or_insert_with(|| {
                    let pa = self.nodes[a.index()].position;
                    let pb = self.nodes[b.index()].position;
                    let id = NodeId(nodes.len() as u32);
                    nodes.push(Node {
                        position: [
                            0.5 * (pa[0] + pb[0]),
                            0.5 * (pa[1] + pb[1]),
                            0.5 * (pa[2] + pb[2]),
                        ],
                    });
                    id
                });
            }

            elements.push(Element::Quad8([
                quad[0], quad[1], quad[2], quad[3], midside[0], midside[1], midside[2], midside[3],
            ]));
        }

        let mesh = Mesh { nodes, elements };
        mesh.validate()?;
        Ok(mesh)
    }

    /// Promote a purely linear hexahedral mesh to straight-sided quadratic
    /// hexahedra by inserting one shared midpoint node per unique edge.
    pub fn promote_to_hex20(&self) -> Result<Mesh, MeshError> {
        self.validate()?;

        let mut nodes = self.nodes.clone();
        let mut midpoint_by_edge: BTreeMap<(u32, u32), NodeId> = BTreeMap::new();
        let mut elements = Vec::with_capacity(self.elements.len());

        for (index, element) in self.elements.iter().enumerate() {
            let Element::Hex8(hex) = element else {
                return Err(MeshError::ExpectedLinearHexahedron { element: index });
            };

            let mut midside = [NodeId(0); 12];
            for (edge_index, [a_index, b_index]) in HEX_EDGES.iter().enumerate() {
                let a = hex[*a_index];
                let b = hex[*b_index];
                let key = (a.0.min(b.0), a.0.max(b.0));
                midside[edge_index] = *midpoint_by_edge.entry(key).or_insert_with(|| {
                    let pa = self.nodes[a.index()].position;
                    let pb = self.nodes[b.index()].position;
                    let id = NodeId(nodes.len() as u32);
                    nodes.push(Node {
                        position: [
                            0.5 * (pa[0] + pb[0]),
                            0.5 * (pa[1] + pb[1]),
                            0.5 * (pa[2] + pb[2]),
                        ],
                    });
                    id
                });
            }

            elements.push(Element::Hex20([
                hex[0],
                hex[1],
                hex[2],
                hex[3],
                hex[4],
                hex[5],
                hex[6],
                hex[7],
                midside[0],
                midside[1],
                midside[2],
                midside[3],
                midside[4],
                midside[5],
                midside[6],
                midside[7],
                midside[8],
                midside[9],
                midside[10],
                midside[11],
            ]));
        }

        let mesh = Mesh { nodes, elements };
        mesh.validate()?;
        Ok(mesh)
    }

    /// Promote all linear elements in a mixed linear mesh to their matching
    /// straight-sided quadratic elements (Tri3 -> Tri6, Quad4 -> Quad8,
    /// Tet4 -> Tet10, Hex8 -> Hex20). One shared midpoint node is inserted
    /// per unique edge, so interfaces between mixed linear element types stay
    /// conforming after promotion.
    pub fn promote_to_quadratic(&self) -> Result<Mesh, MeshError> {
        self.validate()?;

        let mut nodes = self.nodes.clone();
        let mut midpoint_by_edge: BTreeMap<(u32, u32), NodeId> = BTreeMap::new();
        let mut elements = Vec::with_capacity(self.elements.len());

        for (index, element) in self.elements.iter().enumerate() {
            match *element {
                Element::Tri3(tri) => {
                    let mut midside = [NodeId(0); 3];
                    for (edge_index, [a_index, b_index]) in
                        [[0, 1], [1, 2], [2, 0]].into_iter().enumerate()
                    {
                        midside[edge_index] = shared_midpoint(
                            &self.nodes,
                            &mut nodes,
                            &mut midpoint_by_edge,
                            tri[a_index],
                            tri[b_index],
                        );
                    }
                    elements.push(Element::Tri6([
                        tri[0], tri[1], tri[2], midside[0], midside[1], midside[2],
                    ]));
                }
                Element::Quad4(quad) => {
                    let mut midside = [NodeId(0); 4];
                    for (edge_index, [a_index, b_index]) in QUAD_EDGES.iter().enumerate() {
                        midside[edge_index] = shared_midpoint(
                            &self.nodes,
                            &mut nodes,
                            &mut midpoint_by_edge,
                            quad[*a_index],
                            quad[*b_index],
                        );
                    }
                    elements.push(Element::Quad8([
                        quad[0], quad[1], quad[2], quad[3], midside[0], midside[1], midside[2],
                        midside[3],
                    ]));
                }
                Element::Tet4(tet) => {
                    let mut midside = [NodeId(0); 6];
                    for (edge_index, [a_index, b_index]) in TET_EDGES.iter().enumerate() {
                        midside[edge_index] = shared_midpoint(
                            &self.nodes,
                            &mut nodes,
                            &mut midpoint_by_edge,
                            tet[*a_index],
                            tet[*b_index],
                        );
                    }
                    elements.push(Element::Tet10([
                        tet[0], tet[1], tet[2], tet[3], midside[0], midside[1], midside[2],
                        midside[3], midside[4], midside[5],
                    ]));
                }
                Element::Hex8(hex) => {
                    let mut midside = [NodeId(0); 12];
                    for (edge_index, [a_index, b_index]) in HEX_EDGES.iter().enumerate() {
                        midside[edge_index] = shared_midpoint(
                            &self.nodes,
                            &mut nodes,
                            &mut midpoint_by_edge,
                            hex[*a_index],
                            hex[*b_index],
                        );
                    }
                    elements.push(Element::Hex20([
                        hex[0],
                        hex[1],
                        hex[2],
                        hex[3],
                        hex[4],
                        hex[5],
                        hex[6],
                        hex[7],
                        midside[0],
                        midside[1],
                        midside[2],
                        midside[3],
                        midside[4],
                        midside[5],
                        midside[6],
                        midside[7],
                        midside[8],
                        midside[9],
                        midside[10],
                        midside[11],
                    ]));
                }
                _ => return Err(MeshError::ExpectedLinearElement { element: index }),
            }
        }

        let mesh = Mesh { nodes, elements };
        mesh.validate()?;
        Ok(mesh)
    }

    /// Alias for [`Mesh::promote_to_quadratic`].
    pub fn promote_linear_to_quadratic(&self) -> Result<Mesh, MeshError> {
        self.promote_to_quadratic()
    }
}

fn shared_midpoint(
    base_nodes: &[Node],
    nodes: &mut Vec<Node>,
    midpoint_by_edge: &mut BTreeMap<(u32, u32), NodeId>,
    a: NodeId,
    b: NodeId,
) -> NodeId {
    let key = (a.0.min(b.0), a.0.max(b.0));
    *midpoint_by_edge.entry(key).or_insert_with(|| {
        let pa = base_nodes[a.index()].position;
        let pb = base_nodes[b.index()].position;
        let id = NodeId(nodes.len() as u32);
        nodes.push(Node {
            position: [
                0.5 * (pa[0] + pb[0]),
                0.5 * (pa[1] + pb[1]),
                0.5 * (pa[2] + pb[2]),
            ],
        });
        id
    })
}

/// Check that the isoparametric Tri6 mapping has a valid Jacobian at the
/// vertices, edge midpoints and centroid. Uniformly clockwise meshes are
/// accepted; a changing sign means the mapping folds over itself.
fn valid_tri6_mapping(coords: &[[f64; 2]; 6], tolerance: f64) -> bool {
    const SAMPLE_POINTS: [[f64; 2]; 7] = [
        [0.0, 0.0],
        [1.0, 0.0],
        [0.0, 1.0],
        [0.5, 0.0],
        [0.5, 0.5],
        [0.0, 0.5],
        [1.0 / 3.0, 1.0 / 3.0],
    ];

    let mut sign = 0.0_f64;
    for [u, v] in SAMPLE_POINTS {
        let (du, dv) = tri6_shape_derivatives(u, v);
        let mut xu = 0.0;
        let mut xv = 0.0;
        let mut yu = 0.0;
        let mut yv = 0.0;
        for i in 0..6 {
            xu += du[i] * coords[i][0];
            xv += dv[i] * coords[i][0];
            yu += du[i] * coords[i][1];
            yv += dv[i] * coords[i][1];
        }
        let det = xu * yv - xv * yu;
        if !det.is_finite() || det.abs() <= tolerance {
            return false;
        }
        if sign == 0.0 {
            sign = det.signum();
        } else if det.signum() != sign {
            return false;
        }
    }
    true
}

/// Derivatives of the four Quad4 shape functions with respect to the reference
/// square coordinates `(xi, eta)` in `[-1, 1]^2`. Local nodes are
/// `(-1,-1)`, `(1,-1)`, `(1,1)`, `(-1,1)`.
pub fn quad4_shape_derivatives(xi: f64, eta: f64) -> ([f64; 4], [f64; 4]) {
    let du = [
        -0.25 * (1.0 - eta),
        0.25 * (1.0 - eta),
        0.25 * (1.0 + eta),
        -0.25 * (1.0 + eta),
    ];
    let dv = [
        -0.25 * (1.0 - xi),
        -0.25 * (1.0 + xi),
        0.25 * (1.0 + xi),
        0.25 * (1.0 - xi),
    ];
    (du, dv)
}

/// Check that the isoparametric Quad4 mapping has a valid, consistently
/// oriented Jacobian at the corners, edge midpoints and center.
fn valid_quad4_mapping(coords: &[[f64; 2]; 4], tolerance: f64) -> bool {
    let mut sign = 0.0_f64;
    for eta in [-1.0, 0.0, 1.0] {
        for xi in [-1.0, 0.0, 1.0] {
            let (du, dv) = quad4_shape_derivatives(xi, eta);
            let mut xu = 0.0;
            let mut xv = 0.0;
            let mut yu = 0.0;
            let mut yv = 0.0;
            for i in 0..4 {
                xu += du[i] * coords[i][0];
                xv += dv[i] * coords[i][0];
                yu += du[i] * coords[i][1];
                yv += dv[i] * coords[i][1];
            }
            let det = xu * yv - xv * yu;
            if !det.is_finite() || det.abs() <= tolerance {
                return false;
            }
            if sign == 0.0 {
                sign = det.signum();
            } else if det.signum() != sign {
                return false;
            }
        }
    }
    true
}

/// Derivatives of the eight Quad8 serendipity shape functions with respect to
/// the reference square coordinates `(xi, eta)`. Local nodes are the four
/// Quad4 corners followed by the edge midpoints `(0-1, 1-2, 2-3, 3-0)`.
pub fn quad8_shape_derivatives(xi: f64, eta: f64) -> ([f64; 8], [f64; 8]) {
    let du = [
        0.25 * (1.0 - eta) * (2.0 * xi + eta),
        0.25 * (1.0 - eta) * (2.0 * xi - eta),
        0.25 * (1.0 + eta) * (2.0 * xi + eta),
        0.25 * (1.0 + eta) * (2.0 * xi - eta),
        -xi * (1.0 - eta),
        0.5 * (1.0 - eta * eta),
        -xi * (1.0 + eta),
        -0.5 * (1.0 - eta * eta),
    ];
    let dv = [
        0.25 * (1.0 - xi) * (xi + 2.0 * eta),
        0.25 * (1.0 + xi) * (-xi + 2.0 * eta),
        0.25 * (1.0 + xi) * (xi + 2.0 * eta),
        0.25 * (1.0 - xi) * (-xi + 2.0 * eta),
        -0.5 * (1.0 - xi * xi),
        -(1.0 + xi) * eta,
        0.5 * (1.0 - xi * xi),
        -(1.0 - xi) * eta,
    ];
    (du, dv)
}

/// Check that the isoparametric Quad8 mapping has a valid, consistently
/// oriented Jacobian at the reference nodes, center and Gauss points.
fn valid_quad8_mapping(coords: &[[f64; 2]; 8], tolerance: f64) -> bool {
    const A: f64 = 0.577_350_269_189_625_7;
    let mut sign = 0.0_f64;
    let mut check = |xi: f64, eta: f64| -> bool {
        let (du, dv) = quad8_shape_derivatives(xi, eta);
        let mut xu = 0.0;
        let mut xv = 0.0;
        let mut yu = 0.0;
        let mut yv = 0.0;
        for i in 0..8 {
            xu += du[i] * coords[i][0];
            xv += dv[i] * coords[i][0];
            yu += du[i] * coords[i][1];
            yv += dv[i] * coords[i][1];
        }
        let det = xu * yv - xv * yu;
        if !det.is_finite() || det.abs() <= tolerance {
            return false;
        }
        if sign == 0.0 {
            sign = det.signum();
        } else if det.signum() != sign {
            return false;
        }
        true
    };

    for eta in [-1.0, 0.0, 1.0] {
        for xi in [-1.0, 0.0, 1.0] {
            if !check(xi, eta) {
                return false;
            }
        }
    }
    for eta in [-A, A] {
        for xi in [-A, A] {
            if !check(xi, eta) {
                return false;
            }
        }
    }
    true
}

/// Derivatives of the eight Hex8 shape functions with respect to the reference
/// cube coordinates `(xi, eta, zeta)`, returned per local node in order
/// `[dN/dxi, dN/deta, dN/dzeta]`. Local nodes are `(±1, ±1, ±1)` with the
/// bottom face (`zeta = -1`) first, then the top face.
pub fn hex8_shape_derivatives([xi, eta, zeta]: [f64; 3]) -> [[f64; 3]; 8] {
    const SIGNS: [[f64; 3]; 8] = [
        [-1.0, -1.0, -1.0],
        [1.0, -1.0, -1.0],
        [1.0, 1.0, -1.0],
        [-1.0, 1.0, -1.0],
        [-1.0, -1.0, 1.0],
        [1.0, -1.0, 1.0],
        [1.0, 1.0, 1.0],
        [-1.0, 1.0, 1.0],
    ];

    let mut derivatives = [[0.0_f64; 3]; 8];
    for (i, [sxi, seta, szeta]) in SIGNS.iter().enumerate() {
        let xi_term = 1.0 + xi * sxi;
        let eta_term = 1.0 + eta * seta;
        let zeta_term = 1.0 + zeta * szeta;
        derivatives[i] = [
            0.125 * sxi * eta_term * zeta_term,
            0.125 * seta * xi_term * zeta_term,
            0.125 * szeta * xi_term * eta_term,
        ];
    }
    derivatives
}

/// Check that the isoparametric Hex8 mapping has a valid, consistently
/// oriented Jacobian across the reference cube.
fn valid_hex8_mapping(coords: &[[f64; 3]; 8], tolerance: f64) -> bool {
    let mut sign = 0.0_f64;
    for zeta in [-1.0, 0.0, 1.0] {
        for eta in [-1.0, 0.0, 1.0] {
            for xi in [-1.0, 0.0, 1.0] {
                let derivatives = hex8_shape_derivatives([xi, eta, zeta]);
                let mut jacobian = [[0.0_f64; 3]; 3];
                for i in 0..8 {
                    for row in 0..3 {
                        for column in 0..3 {
                            jacobian[row][column] += coords[i][row] * derivatives[i][column];
                        }
                    }
                }
                let det = jacobian[0][0]
                    * (jacobian[1][1] * jacobian[2][2] - jacobian[1][2] * jacobian[2][1])
                    - jacobian[0][1]
                        * (jacobian[1][0] * jacobian[2][2] - jacobian[1][2] * jacobian[2][0])
                    + jacobian[0][2]
                        * (jacobian[1][0] * jacobian[2][1] - jacobian[1][1] * jacobian[2][0]);
                if !det.is_finite() || det.abs() <= tolerance {
                    return false;
                }
                if sign == 0.0 {
                    sign = det.signum();
                } else if det.signum() != sign {
                    return false;
                }
            }
        }
    }
    true
}

/// Derivatives of the twenty Hex20 serendipity shape functions with respect to
/// the reference cube coordinates `(xi, eta, zeta)`, returned per local node in
/// order `[dN/dxi, dN/deta, dN/dzeta]`. The first eight nodes are the Hex8
/// corners and nodes 8..19 are the edge midpoints in [`HEX_EDGES`] order.
pub fn hex20_shape_derivatives([xi, eta, zeta]: [f64; 3]) -> [[f64; 3]; 20] {
    const CORNER_SIGNS: [[f64; 3]; 8] = [
        [-1.0, -1.0, -1.0],
        [1.0, -1.0, -1.0],
        [1.0, 1.0, -1.0],
        [-1.0, 1.0, -1.0],
        [-1.0, -1.0, 1.0],
        [1.0, -1.0, 1.0],
        [1.0, 1.0, 1.0],
        [-1.0, 1.0, 1.0],
    ];

    let mut derivatives = [[0.0_f64; 3]; 20];
    for (i, [sx, sy, sz]) in CORNER_SIGNS.iter().enumerate() {
        let x_term = 1.0 + xi * sx;
        let y_term = 1.0 + eta * sy;
        let z_term = 1.0 + zeta * sz;
        derivatives[i] = [
            0.125 * sx * y_term * z_term * (2.0 * xi * sx + eta * sy + zeta * sz - 1.0),
            0.125 * sy * x_term * z_term * (xi * sx + 2.0 * eta * sy + zeta * sz - 1.0),
            0.125 * sz * x_term * y_term * (xi * sx + eta * sy + 2.0 * zeta * sz - 1.0),
        ];
    }

    // Edge midpoints in HEX_EDGES order. Each edge varies one coordinate and
    // fixes the other two at ±1.
    let edge_derivatives = [
        // 0-1: along xi, eta=-1, zeta=-1
        [
            -0.5 * xi * (1.0 - eta) * (1.0 - zeta),
            -0.25 * (1.0 - xi * xi) * (1.0 - zeta),
            -0.25 * (1.0 - xi * xi) * (1.0 - eta),
        ],
        // 1-2: along eta, xi=1, zeta=-1
        [
            0.25 * (1.0 - eta * eta) * (1.0 - zeta),
            -0.5 * eta * (1.0 + xi) * (1.0 - zeta),
            -0.25 * (1.0 + xi) * (1.0 - eta * eta),
        ],
        // 2-3: along xi, eta=1, zeta=-1
        [
            -0.5 * xi * (1.0 + eta) * (1.0 - zeta),
            0.25 * (1.0 - xi * xi) * (1.0 - zeta),
            -0.25 * (1.0 - xi * xi) * (1.0 + eta),
        ],
        // 3-0: along eta, xi=-1, zeta=-1
        [
            -0.25 * (1.0 - eta * eta) * (1.0 - zeta),
            -0.5 * eta * (1.0 - xi) * (1.0 - zeta),
            -0.25 * (1.0 - xi) * (1.0 - eta * eta),
        ],
        // 4-5: along xi, eta=-1, zeta=1
        [
            -0.5 * xi * (1.0 - eta) * (1.0 + zeta),
            -0.25 * (1.0 - xi * xi) * (1.0 + zeta),
            0.25 * (1.0 - xi * xi) * (1.0 - eta),
        ],
        // 5-6: along eta, xi=1, zeta=1
        [
            0.25 * (1.0 - eta * eta) * (1.0 + zeta),
            -0.5 * eta * (1.0 + xi) * (1.0 + zeta),
            0.25 * (1.0 + xi) * (1.0 - eta * eta),
        ],
        // 6-7: along xi, eta=1, zeta=1
        [
            -0.5 * xi * (1.0 + eta) * (1.0 + zeta),
            0.25 * (1.0 - xi * xi) * (1.0 + zeta),
            0.25 * (1.0 - xi * xi) * (1.0 + eta),
        ],
        // 7-4: along eta, xi=-1, zeta=1
        [
            -0.25 * (1.0 - eta * eta) * (1.0 + zeta),
            -0.5 * eta * (1.0 - xi) * (1.0 + zeta),
            0.25 * (1.0 - xi) * (1.0 - eta * eta),
        ],
        // 0-4: along zeta, xi=-1, eta=-1
        [
            -0.25 * (1.0 - eta) * (1.0 - zeta * zeta),
            -0.25 * (1.0 - xi) * (1.0 - zeta * zeta),
            -0.5 * zeta * (1.0 - xi) * (1.0 - eta),
        ],
        // 1-5: along zeta, xi=1, eta=-1
        [
            0.25 * (1.0 - eta) * (1.0 - zeta * zeta),
            -0.25 * (1.0 + xi) * (1.0 - zeta * zeta),
            -0.5 * zeta * (1.0 + xi) * (1.0 - eta),
        ],
        // 2-6: along zeta, xi=1, eta=1
        [
            0.25 * (1.0 + eta) * (1.0 - zeta * zeta),
            0.25 * (1.0 + xi) * (1.0 - zeta * zeta),
            -0.5 * zeta * (1.0 + xi) * (1.0 + eta),
        ],
        // 3-7: along zeta, xi=-1, eta=1
        [
            -0.25 * (1.0 + eta) * (1.0 - zeta * zeta),
            0.25 * (1.0 - xi) * (1.0 - zeta * zeta),
            -0.5 * zeta * (1.0 - xi) * (1.0 + eta),
        ],
    ];
    for (i, derivative) in edge_derivatives.into_iter().enumerate() {
        derivatives[8 + i] = derivative;
    }
    derivatives
}

/// Check that the isoparametric Hex20 mapping has a valid, consistently
/// oriented Jacobian at the reference nodes, center and Gauss points.
fn valid_hex20_mapping(coords: &[[f64; 3]; 20], tolerance: f64) -> bool {
    const A: f64 = 0.577_350_269_189_625_7;
    let mut sign = 0.0_f64;
    let mut check = |xi: f64, eta: f64, zeta: f64| -> bool {
        let derivatives = hex20_shape_derivatives([xi, eta, zeta]);
        let mut jacobian = [[0.0_f64; 3]; 3];
        for i in 0..20 {
            for row in 0..3 {
                for column in 0..3 {
                    jacobian[row][column] += coords[i][row] * derivatives[i][column];
                }
            }
        }
        let det = jacobian[0][0]
            * (jacobian[1][1] * jacobian[2][2] - jacobian[1][2] * jacobian[2][1])
            - jacobian[0][1] * (jacobian[1][0] * jacobian[2][2] - jacobian[1][2] * jacobian[2][0])
            + jacobian[0][2] * (jacobian[1][0] * jacobian[2][1] - jacobian[1][1] * jacobian[2][0]);
        if !det.is_finite() || det.abs() <= tolerance {
            return false;
        }
        if sign == 0.0 {
            sign = det.signum();
        } else if det.signum() != sign {
            return false;
        }
        true
    };

    for zeta in [-1.0, 0.0, 1.0] {
        for eta in [-1.0, 0.0, 1.0] {
            for xi in [-1.0, 0.0, 1.0] {
                if !check(xi, eta, zeta) {
                    return false;
                }
            }
        }
    }
    for zeta in [-A, A] {
        for eta in [-A, A] {
            for xi in [-A, A] {
                if !check(xi, eta, zeta) {
                    return false;
                }
            }
        }
    }
    true
}

/// Derivatives of the six Tri6 shape functions with respect to the reference
/// triangle coordinates `(u, v)`, where `L2 = u`, `L3 = v`, `L1 = 1 - u - v`.
pub fn tri6_shape_derivatives(u: f64, v: f64) -> ([f64; 6], [f64; 6]) {
    let l1 = 1.0 - u - v;
    let l2 = u;
    let l3 = v;
    let du = [
        1.0 - 4.0 * l1,
        4.0 * l2 - 1.0,
        0.0,
        4.0 * (l1 - l2),
        4.0 * l3,
        -4.0 * l3,
    ];
    let dv = [
        1.0 - 4.0 * l1,
        0.0,
        4.0 * l3 - 1.0,
        -4.0 * l2,
        4.0 * l2,
        4.0 * (l1 - l3),
    ];
    (du, dv)
}

/// Check that the isoparametric Tet10 mapping has a valid Jacobian at the
/// vertices, edge midpoints, face centroids and centroid.
fn valid_tet10_mapping(coords: &[[f64; 3]; 10], tolerance: f64) -> bool {
    const SAMPLES: [[f64; 4]; 15] = [
        [1.0, 0.0, 0.0, 0.0],
        [0.0, 1.0, 0.0, 0.0],
        [0.0, 0.0, 1.0, 0.0],
        [0.0, 0.0, 0.0, 1.0],
        [0.5, 0.5, 0.0, 0.0],
        [0.0, 0.5, 0.5, 0.0],
        [0.5, 0.0, 0.5, 0.0],
        [0.5, 0.0, 0.0, 0.5],
        [0.0, 0.5, 0.0, 0.5],
        [0.0, 0.0, 0.5, 0.5],
        [1.0 / 3.0, 1.0 / 3.0, 1.0 / 3.0, 0.0],
        [1.0 / 3.0, 1.0 / 3.0, 0.0, 1.0 / 3.0],
        [1.0 / 3.0, 0.0, 1.0 / 3.0, 1.0 / 3.0],
        [0.0, 1.0 / 3.0, 1.0 / 3.0, 1.0 / 3.0],
        [0.25, 0.25, 0.25, 0.25],
    ];

    let mut sign = 0.0_f64;
    for l in SAMPLES {
        let derivatives = tet10_shape_derivatives(l);
        let mut jacobian = [[0.0_f64; 3]; 3];
        for i in 0..10 {
            for row in 0..3 {
                for column in 0..3 {
                    jacobian[row][column] += coords[i][row] * derivatives[i][column];
                }
            }
        }
        let det = jacobian[0][0]
            * (jacobian[1][1] * jacobian[2][2] - jacobian[1][2] * jacobian[2][1])
            - jacobian[0][1] * (jacobian[1][0] * jacobian[2][2] - jacobian[1][2] * jacobian[2][0])
            + jacobian[0][2] * (jacobian[1][0] * jacobian[2][1] - jacobian[1][1] * jacobian[2][0]);
        if !det.is_finite() || det.abs() <= tolerance {
            return false;
        }
        if sign == 0.0 {
            sign = det.signum();
        } else if det.signum() != sign {
            return false;
        }
    }
    true
}

/// Derivatives of the ten Tet10 shape functions with respect to the reference
/// coordinates `(r, s, t) = (L2, L3, L4)`, returned per local node in order
/// `[dN/dr, dN/ds, dN/dt]`. `l = [L1, L2, L3, L4]` are barycentric
/// coordinates; the first four local nodes are the vertices and nodes 4..9
/// are the edge midpoints in [`TET_EDGES`] order.
pub fn tet10_shape_derivatives(l: [f64; 4]) -> [[f64; 3]; 10] {
    let mut d_ld = [[0.0_f64; 4]; 10];
    for i in 0..4 {
        d_ld[i][i] = 4.0 * l[i] - 1.0;
    }
    for (edge_index, [a, b]) in TET_EDGES.iter().enumerate() {
        let node = 4 + edge_index;
        d_ld[node][*a] = 4.0 * l[*b];
        d_ld[node][*b] = 4.0 * l[*a];
    }

    let mut derivatives = [[0.0_f64; 3]; 10];
    for i in 0..10 {
        derivatives[i] = [
            d_ld[i][1] - d_ld[i][0],
            d_ld[i][2] - d_ld[i][0],
            d_ld[i][3] - d_ld[i][0],
        ];
    }
    derivatives
}

#[derive(Clone, Debug, PartialEq, Eq)]
pub enum MeshError {
    Empty,
    NonFiniteCoordinate,
    NodeIndexOutOfRange { element: usize },
    DegenerateElement { element: usize },
    MixedDimensions { element: usize },
    NonConformingEdge { element: usize },
    ExpectedLinearTriangle { element: usize },
    ExpectedLinearQuadrilateral { element: usize },
    ExpectedLinearTetrahedron { element: usize },
    ExpectedLinearHexahedron { element: usize },
    ExpectedLinearElement { element: usize },
}

impl fmt::Display for MeshError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Empty => write!(f, "mesh is empty"),
            Self::NonFiniteCoordinate => write!(f, "mesh contains a non-finite coordinate"),
            Self::NodeIndexOutOfRange { element } => {
                write!(f, "element {element} references a node outside the mesh")
            }
            Self::DegenerateElement { element } => {
                write!(
                    f,
                    "element {element} is degenerate, inverted or has repeated nodes"
                )
            }
            Self::MixedDimensions { element } => {
                write!(f, "element {element} mixes 2D and 3D elements in one mesh")
            }
            Self::NonConformingEdge { element } => {
                write!(
                    f,
                    "element {element} has a non-conforming edge (mixed element order or mismatched midside node)"
                )
            }
            Self::ExpectedLinearTriangle { element } => {
                write!(
                    f,
                    "element {element} is not a linear triangle; only Tri3 meshes can be promoted"
                )
            }
            Self::ExpectedLinearQuadrilateral { element } => {
                write!(
                    f,
                    "element {element} is not a linear quadrilateral; only Quad4 meshes can be promoted"
                )
            }
            Self::ExpectedLinearTetrahedron { element } => {
                write!(
                    f,
                    "element {element} is not a linear tetrahedron; only Tet4 meshes can be promoted"
                )
            }
            Self::ExpectedLinearHexahedron { element } => {
                write!(
                    f,
                    "element {element} is not a linear hexahedron; only Hex8 meshes can be promoted"
                )
            }
            Self::ExpectedLinearElement { element } => {
                write!(
                    f,
                    "element {element} is not a supported linear element; only purely linear meshes can be promoted together"
                )
            }
        }
    }
}

impl Error for MeshError {}

/// Signed area of a 2D triangle; positive means counter-clockwise.
pub fn signed_area2(a: [f64; 2], b: [f64; 2], c: [f64; 2]) -> f64 {
    0.5 * ((b[0] - a[0]) * (c[1] - a[1]) - (c[0] - a[0]) * (b[1] - a[1]))
}

/// Six times the signed volume of the tetrahedron `(a, b, c, d)`.
pub fn signed_volume6(a: [f64; 3], b: [f64; 3], c: [f64; 3], d: [f64; 3]) -> f64 {
    let ab = [b[0] - a[0], b[1] - a[1], b[2] - a[2]];
    let ac = [c[0] - a[0], c[1] - a[1], c[2] - a[2]];
    let ad = [d[0] - a[0], d[1] - a[1], d[2] - a[2]];
    ab[0] * (ac[1] * ad[2] - ac[2] * ad[1]) - ab[1] * (ac[0] * ad[2] - ac[2] * ad[0])
        + ab[2] * (ac[0] * ad[1] - ac[1] * ad[0])
}
