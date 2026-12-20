use crate::material::Analysis;
use crate::mesh::NodeId;

/// Dense index of one scalar degree of freedom in the global system.
///
/// The layout is `index = node * dofs_per_node + component`, where
/// `dofs_per_node` is 2 in plane analyses and 3 in solid analyses. Use the
/// [`DofMap`] to convert between IDs and node/component pairs.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub struct DofId(pub u32);

impl DofId {
    pub const fn index(self) -> usize {
        self.0 as usize
    }
}

#[derive(Clone, Debug)]
pub struct DofMap {
    node_count: usize,
    dofs_per_node: usize,
}

impl DofMap {
    pub fn new(node_count: usize, dofs_per_node: usize) -> Self {
        debug_assert!((1..=3).contains(&dofs_per_node));
        Self {
            node_count,
            dofs_per_node,
        }
    }

    pub fn from_analysis(node_count: usize, analysis: Analysis) -> Self {
        Self::new(node_count, analysis.dofs_per_node())
    }

    pub fn node_count(&self) -> usize {
        self.node_count
    }

    pub fn dofs_per_node(&self) -> usize {
        self.dofs_per_node
    }

    pub fn ndof(&self) -> usize {
        self.node_count * self.dofs_per_node
    }

    pub fn dof(&self, node: NodeId, component: usize) -> DofId {
        debug_assert!(component < self.dofs_per_node);
        DofId((node.0 as usize * self.dofs_per_node + component) as u32)
    }

    pub fn node_of(&self, dof: DofId) -> NodeId {
        NodeId((dof.index() / self.dofs_per_node) as u32)
    }

    pub fn component_of(&self, dof: DofId) -> usize {
        dof.index() % self.dofs_per_node
    }

    pub fn node_dofs(&self, node: NodeId) -> Vec<DofId> {
        (0..self.dofs_per_node)
            .map(|component| self.dof(node, component))
            .collect()
    }
}
