use std::collections::BTreeMap;

use fem_types::format::{Boundary, DofLink, DofRef, DofValue};

use crate::dof::{DofId, DofMap};
use crate::material::Analysis;
use crate::mesh::NodeId;

/// A linear multi-point constraint `u_slave = u_master + offset`.
///
/// The relation is applied to the assembled global system, so the two DOFs do
/// not have to belong to the same element. Periodic boundary conditions are
/// expressed as links between opposite boundary nodes; the offset is the
/// macroscopic displacement jump across the cell.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Constraint {
    pub slave: DofId,
    pub master: DofId,
    pub offset: f64,
}

impl Constraint {
    pub fn new(slave: DofId, master: DofId, offset: f64) -> Self {
        Self {
            slave,
            master,
            offset,
        }
    }
}

#[derive(Clone, Debug, Default)]
pub struct BoundaryConditions {
    /// Prescribed displacement by DOF. A fixed DOF is stored with value zero.
    pub prescribed: BTreeMap<DofId, f64>,
    /// Nodal force by DOF.
    pub forces: BTreeMap<DofId, f64>,
    /// Multi-point constraints, applied after assembly.
    pub links: Vec<Constraint>,
}

impl BoundaryConditions {
    pub fn force_vector(&self, dof_map: &DofMap) -> Vec<f64> {
        let mut f = vec![0.0; dof_map.ndof()];
        for (&dof, &value) in &self.forces {
            if dof.index() < f.len() {
                f[dof.index()] += value;
            }
        }
        f
    }

    pub fn set_prescribed(&mut self, dof: DofId, value: f64) {
        self.prescribed.insert(dof, value);
    }

    pub fn clear_prescribed(&mut self, dof: DofId) {
        self.prescribed.remove(&dof);
    }

    pub fn set_force(&mut self, dof: DofId, value: f64) {
        if value == 0.0 {
            self.forces.remove(&dof);
        } else {
            self.forces.insert(dof, value);
        }
    }

    pub fn clear_force(&mut self, dof: DofId) {
        self.forces.remove(&dof);
    }

    pub fn add_link(&mut self, slave: DofId, master: DofId, offset: f64) {
        self.links.push(Constraint::new(slave, master, offset));
    }

    pub fn clear_links(&mut self) {
        self.links.clear();
    }

    pub fn clear_node(&mut self, dof_map: &DofMap, node: NodeId) {
        for dof in dof_map.node_dofs(node) {
            self.prescribed.remove(&dof);
            self.forces.remove(&dof);
        }
        self.links.retain(|link| {
            dof_map.node_of(link.slave) != node && dof_map.node_of(link.master) != node
        });
    }

    pub fn constrained_dof_count(&self) -> usize {
        self.prescribed.len()
    }

    pub fn link_count(&self) -> usize {
        self.links.len()
    }

    pub fn loaded_dof_count(&self) -> usize {
        self.forces.len()
    }

    /// Convert to the node-based representation used by the file format.
    pub fn to_file(&self, dof_map: &DofMap) -> Boundary {
        Boundary {
            prescribed: self
                .prescribed
                .iter()
                .map(|(&dof, &value)| DofValue {
                    node: dof_map.node_of(dof),
                    component: dof_map.component_of(dof) as u8,
                    value,
                })
                .collect(),
            forces: self
                .forces
                .iter()
                .map(|(&dof, &value)| DofValue {
                    node: dof_map.node_of(dof),
                    component: dof_map.component_of(dof) as u8,
                    value,
                })
                .collect(),
            links: self
                .links
                .iter()
                .map(|link| DofLink {
                    slave: dof_ref(link.slave, dof_map),
                    master: dof_ref(link.master, dof_map),
                    offset: link.offset,
                })
                .collect(),
        }
    }

    /// Build from the node-based file representation. Components that the
    /// analysis does not have (for example `Uz` in a plane model) are rejected
    /// instead of being silently dropped.
    pub fn from_file(
        boundary: &Boundary,
        node_count: usize,
        analysis: Analysis,
    ) -> Result<Self, crate::error::FemError> {
        let dofs_per_node = analysis.dofs_per_node();
        let mut bc = Self::default();
        for entry in &boundary.prescribed {
            bc.set_prescribed(
                dof_from_file(entry, node_count, dofs_per_node)?,
                entry.value,
            );
        }
        for entry in &boundary.forces {
            bc.set_force(
                dof_from_file(entry, node_count, dofs_per_node)?,
                entry.value,
            );
        }
        for link in &boundary.links {
            if !link.offset.is_finite() {
                return Err(crate::error::FemError::InvalidInput(
                    "linear constraint contains a non-finite offset".to_owned(),
                ));
            }
            bc.add_link(
                dof_from_parts(
                    link.slave.node,
                    link.slave.component,
                    node_count,
                    dofs_per_node,
                )?,
                dof_from_parts(
                    link.master.node,
                    link.master.component,
                    node_count,
                    dofs_per_node,
                )?,
                link.offset,
            );
        }
        Ok(bc)
    }
}

fn dof_ref(dof: DofId, dof_map: &DofMap) -> DofRef {
    DofRef {
        node: dof_map.node_of(dof),
        component: dof_map.component_of(dof) as u8,
    }
}

fn dof_from_file(
    entry: &DofValue,
    node_count: usize,
    dofs_per_node: usize,
) -> Result<DofId, crate::error::FemError> {
    dof_from_parts(entry.node, entry.component, node_count, dofs_per_node)
}

fn dof_from_parts(
    node: NodeId,
    component: u8,
    node_count: usize,
    dofs_per_node: usize,
) -> Result<DofId, crate::error::FemError> {
    let node_index = node.index();
    let component = component as usize;

    if node_index >= node_count {
        return Err(crate::error::FemError::InvalidInput(format!(
            "boundary condition references node {} outside the mesh",
            node.0
        )));
    }
    if component >= dofs_per_node {
        return Err(crate::error::FemError::InvalidInput(format!(
            "boundary condition uses component {component} but the analysis only has {dofs_per_node} DOFs per node"
        )));
    }

    Ok(DofId((node_index * dofs_per_node + component) as u32))
}
