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
    /// The first two components are used by the 2D solver. The third component
    /// is kept so that the mesh type can grow into a 3D solver later.
    pub position: [f64; 3],
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum ElementKind {
    Tri3,
    Tri6,
}

/// One finite element.
///
/// Node ordering for [`Element::Tri6`]: the first three nodes are the vertices
/// `(0, 1, 2)` and the last three nodes are the edge midpoints on edges
/// `(0-1, 1-2, 2-0)`. Elements are stored in a single ordered list so that
/// [`ElemId`], section assignments, results and rendering all share one index.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum Element {
    Tri3([NodeId; 3]),
    Tri6([NodeId; 6]),
}

impl Element {
    pub const fn kind(&self) -> ElementKind {
        match self {
            Self::Tri3(_) => ElementKind::Tri3,
            Self::Tri6(_) => ElementKind::Tri6,
        }
    }

    pub const fn node_count(&self) -> usize {
        match self {
            Self::Tri3(_) => 3,
            Self::Tri6(_) => 6,
        }
    }

    pub fn nodes(&self) -> &[NodeId] {
        match self {
            Self::Tri3(nodes) => nodes,
            Self::Tri6(nodes) => nodes,
        }
    }

    /// Return the two endpoint nodes and the optional midside node of each
    /// triangle edge, in local edge order `(0-1, 1-2, 2-0)`.
    pub fn edges(&self) -> [([NodeId; 2], Option<NodeId>); 3] {
        match self {
            Self::Tri3(nodes) => [
                ([nodes[0], nodes[1]], None),
                ([nodes[1], nodes[2]], None),
                ([nodes[2], nodes[0]], None),
            ],
            Self::Tri6(nodes) => [
                ([nodes[0], nodes[1]], Some(nodes[3])),
                ([nodes[1], nodes[2]], Some(nodes[4])),
                ([nodes[2], nodes[0]], Some(nodes[5])),
            ],
        }
    }
}

#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
pub struct Mesh {
    pub nodes: Vec<Node>,
    pub elements: Vec<Element>,
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Bounds2 {
    pub min: [f64; 2],
    pub max: [f64; 2],
}

impl Bounds2 {
    pub fn size(self) -> [f64; 2] {
        [self.max[0] - self.min[0], self.max[1] - self.min[1]]
    }

    pub fn center(self) -> [f64; 2] {
        [
            0.5 * (self.min[0] + self.max[0]),
            0.5 * (self.min[1] + self.max[1]),
        ]
    }

    pub fn diagonal(self) -> f64 {
        let s = self.size();
        (s[0] * s[0] + s[1] * s[1]).sqrt()
    }
}

impl Mesh {
    pub fn node_position(&self, node: NodeId) -> [f64; 2] {
        let p = self.nodes[node.index()].position;
        [p[0], p[1]]
    }

    /// Coordinates of a fixed-size node list in local node order.
    pub fn node_coords<const N: usize>(&self, nodes: &[NodeId; N]) -> [[f64; 2]; N] {
        nodes.map(|node| self.node_position(node))
    }

    pub fn element_coords(&self, element: &Element) -> Vec<[f64; 2]> {
        element
            .nodes()
            .iter()
            .map(|&node| self.node_position(node))
            .collect()
    }

    pub fn count_kind(&self, kind: ElementKind) -> usize {
        self.elements.iter().filter(|e| e.kind() == kind).count()
    }

    pub fn bounds(&self) -> Option<Bounds2> {
        let first = self.nodes.first()?;
        let mut min = [first.position[0], first.position[1]];
        let mut max = min;
        for node in &self.nodes[1..] {
            for c in 0..2 {
                min[c] = min[c].min(node.position[c]);
                max[c] = max[c].max(node.position[c]);
            }
        }
        Some(Bounds2 { min, max })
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
    /// indices in range, non-degenerate elements and conforming edges.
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

        let diagonal = self.bounds().map_or(1.0, Bounds2::diagonal).max(1e-12);
        let area_tolerance = 1e-12 * diagonal * diagonal;

        // Canonical vertex edge -> (first element, midside node if quadratic).
        let mut edge_topology: BTreeMap<(u32, u32), Option<NodeId>> = BTreeMap::new();

        for (index, element) in self.elements.iter().enumerate() {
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
                    let [a, b, c] = self.node_coords(tri);
                    if signed_area2(a, b, c).abs() <= area_tolerance {
                        return Err(MeshError::DegenerateElement { element: index });
                    }
                }
                Element::Tri6(tri) => {
                    let coords = self.node_coords(tri);
                    if !valid_tri6_mapping(&coords, area_tolerance) {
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

#[derive(Clone, Debug, PartialEq, Eq)]
pub enum MeshError {
    Empty,
    NonFiniteCoordinate,
    NodeIndexOutOfRange { element: usize },
    DegenerateElement { element: usize },
    NonConformingEdge { element: usize },
    ExpectedLinearTriangle { element: usize },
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
        }
    }
}

impl Error for MeshError {}

/// Signed area of a 2D triangle; positive means counter-clockwise.
pub fn signed_area2(a: [f64; 2], b: [f64; 2], c: [f64; 2]) -> f64 {
    0.5 * ((b[0] - a[0]) * (c[1] - a[1]) - (c[0] - a[0]) * (b[1] - a[1]))
}
