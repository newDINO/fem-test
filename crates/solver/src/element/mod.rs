pub mod tri3;
pub mod tri6;

use nalgebra::{DMatrix, SVector};

use crate::error::FemError;
use crate::material::{Material, PlaneModel, Section};
use crate::mesh::{Element, Mesh};
use crate::result::StressValue;

pub use tri3::{Tri3BMatrix, Tri3KMatrix, Tri3Kernel};
pub use tri6::{TRI6_NODE_LOCALS, Tri6BMatrix, Tri6KMatrix, Tri6Kernel};

/// Runtime-dispatched element kernel used by assembly and stress recovery.
///
/// New element types only need a new kernel variant and an entry here; the
/// global DOF numbering, constraints and solver stay element-independent.
#[derive(Clone, Copy, Debug)]
pub enum ElementKernel {
    Tri3(Tri3Kernel),
    Tri6(Tri6Kernel),
}

impl ElementKernel {
    pub fn new(
        element_index: usize,
        element: Element,
        mesh: &Mesh,
        material: &Material,
        section: &Section,
        plane_model: PlaneModel,
    ) -> Result<Self, FemError> {
        match element {
            Element::Tri3(nodes) => Ok(Self::Tri3(Tri3Kernel::new(
                element_index,
                mesh.node_coords(&nodes),
                material,
                section,
                plane_model,
            )?)),
            Element::Tri6(nodes) => Ok(Self::Tri6(Tri6Kernel::new(
                element_index,
                mesh.node_coords(&nodes),
                material,
                section,
                plane_model,
            )?)),
        }
    }

    pub const fn node_count(&self) -> usize {
        match self {
            Self::Tri3(_) => 3,
            Self::Tri6(_) => 6,
        }
    }

    pub const fn ndof(&self) -> usize {
        self.node_count() * 2
    }

    pub fn stiffness(&self) -> Result<DMatrix<f64>, FemError> {
        match self {
            Self::Tri3(kernel) => {
                let k = kernel.stiffness();
                Ok(DMatrix::from_iterator(
                    k.nrows(),
                    k.ncols(),
                    k.iter().copied(),
                ))
            }
            Self::Tri6(kernel) => {
                let k = kernel.stiffness()?;
                Ok(DMatrix::from_iterator(
                    k.nrows(),
                    k.ncols(),
                    k.iter().copied(),
                ))
            }
        }
    }

    pub fn stress_samples(&self, local_displacement: &[f64]) -> Result<Vec<StressValue>, FemError> {
        let expected = self.ndof();
        if local_displacement.len() != expected {
            return Err(FemError::InvalidInput(format!(
                "element displacement has {} entries, expected {expected}",
                local_displacement.len()
            )));
        }
        match self {
            Self::Tri3(kernel) => {
                let ue = SVector::<f64, 6>::from_column_slice(local_displacement);
                Ok(kernel.stress_samples(&ue))
            }
            Self::Tri6(kernel) => {
                let ue = SVector::<f64, 12>::from_column_slice(local_displacement);
                kernel.stress_samples(&ue)
            }
        }
    }
}
