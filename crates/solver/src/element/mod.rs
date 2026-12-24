pub mod hex20;
pub mod hex8;
pub mod quad4;
pub mod quad8;
pub mod tet10;
pub mod tet4;
pub mod tri3;
pub mod tri6;

use nalgebra::{DMatrix, SVector};

use crate::error::FemError;
use crate::material::{Analysis, Material, Section};
use crate::mesh::{Element, Mesh};
use crate::result::StressValue;

pub use hex8::{HEX8_NODE_LOCALS, Hex8BMatrix, Hex8KMatrix, Hex8Kernel};
pub use hex20::{HEX20_NODE_LOCALS, Hex20BMatrix, Hex20KMatrix, Hex20Kernel};
pub use quad4::{QUAD4_NODE_LOCALS, Quad4BMatrix, Quad4KMatrix, Quad4Kernel};
pub use quad8::{QUAD8_NODE_LOCALS, Quad8BMatrix, Quad8KMatrix, Quad8Kernel};
pub use tet4::{Tet4BMatrix, Tet4KMatrix, Tet4Kernel};
pub use tet10::{TET10_NODE_LOCALS, Tet10BMatrix, Tet10KMatrix, Tet10Kernel};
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
    Quad4(Quad4Kernel),
    Quad8(Quad8Kernel),
    Tet4(Tet4Kernel),
    Tet10(Tet10Kernel),
    Hex8(Hex8Kernel),
    Hex20(Hex20Kernel),
}

impl ElementKernel {
    pub fn new(
        element_index: usize,
        element: Element,
        mesh: &Mesh,
        material: &Material,
        section: &Section,
        analysis: Analysis,
    ) -> Result<Self, FemError> {
        match (element, analysis) {
            (Element::Tri3(nodes), Analysis::Plane(_)) => Ok(Self::Tri3(Tri3Kernel::new(
                element_index,
                mesh.node_coords(&nodes),
                material,
                section,
                analysis,
            )?)),
            (Element::Tri6(nodes), Analysis::Plane(_)) => Ok(Self::Tri6(Tri6Kernel::new(
                element_index,
                mesh.node_coords(&nodes),
                material,
                section,
                analysis,
            )?)),
            (Element::Quad4(nodes), Analysis::Plane(_)) => Ok(Self::Quad4(Quad4Kernel::new(
                element_index,
                mesh.node_coords(&nodes),
                material,
                section,
                analysis,
            )?)),
            (Element::Quad8(nodes), Analysis::Plane(_)) => Ok(Self::Quad8(Quad8Kernel::new(
                element_index,
                mesh.node_coords(&nodes),
                material,
                section,
                analysis,
            )?)),
            (Element::Tet4(nodes), Analysis::Solid3D) => Ok(Self::Tet4(Tet4Kernel::new(
                element_index,
                mesh.node_coords(&nodes),
                material,
                analysis,
            )?)),
            (Element::Tet10(nodes), Analysis::Solid3D) => Ok(Self::Tet10(Tet10Kernel::new(
                element_index,
                mesh.node_coords(&nodes),
                material,
                analysis,
            )?)),
            (Element::Hex8(nodes), Analysis::Solid3D) => Ok(Self::Hex8(Hex8Kernel::new(
                element_index,
                mesh.node_coords(&nodes),
                material,
                analysis,
            )?)),
            (Element::Hex20(nodes), Analysis::Solid3D) => Ok(Self::Hex20(Hex20Kernel::new(
                element_index,
                mesh.node_coords(&nodes),
                material,
                analysis,
            )?)),
            (element, analysis) => Err(FemError::AnalysisMismatch(format!(
                "element {element_index} is a {:?} element but the model uses {analysis:?}",
                element.kind()
            ))),
        }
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

    pub const fn ndof(&self) -> usize {
        match self {
            Self::Tri3(_) => 6,
            Self::Tri6(_) => 12,
            Self::Quad4(_) => 8,
            Self::Quad8(_) => 16,
            Self::Tet4(_) => 12,
            Self::Tet10(_) => 30,
            Self::Hex8(_) => 24,
            Self::Hex20(_) => 60,
        }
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
            Self::Quad4(kernel) => {
                let k = kernel.stiffness()?;
                Ok(DMatrix::from_iterator(
                    k.nrows(),
                    k.ncols(),
                    k.iter().copied(),
                ))
            }
            Self::Quad8(kernel) => {
                let k = kernel.stiffness()?;
                Ok(DMatrix::from_iterator(
                    k.nrows(),
                    k.ncols(),
                    k.iter().copied(),
                ))
            }
            Self::Tet4(kernel) => {
                let k = kernel.stiffness();
                Ok(DMatrix::from_iterator(
                    k.nrows(),
                    k.ncols(),
                    k.iter().copied(),
                ))
            }
            Self::Tet10(kernel) => {
                let k = kernel.stiffness()?;
                Ok(DMatrix::from_iterator(
                    k.nrows(),
                    k.ncols(),
                    k.iter().copied(),
                ))
            }
            Self::Hex8(kernel) => {
                let k = kernel.stiffness()?;
                Ok(DMatrix::from_iterator(
                    k.nrows(),
                    k.ncols(),
                    k.iter().copied(),
                ))
            }
            Self::Hex20(kernel) => {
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
            Self::Quad4(kernel) => {
                let ue = SVector::<f64, 8>::from_column_slice(local_displacement);
                kernel.stress_samples(&ue)
            }
            Self::Quad8(kernel) => {
                let ue = SVector::<f64, 16>::from_column_slice(local_displacement);
                kernel.stress_samples(&ue)
            }
            Self::Tet4(kernel) => {
                let ue = SVector::<f64, 12>::from_column_slice(local_displacement);
                Ok(kernel.stress_samples(&ue))
            }
            Self::Tet10(kernel) => {
                let ue = SVector::<f64, 30>::from_column_slice(local_displacement);
                kernel.stress_samples(&ue)
            }
            Self::Hex8(kernel) => {
                let ue = SVector::<f64, 24>::from_column_slice(local_displacement);
                kernel.stress_samples(&ue)
            }
            Self::Hex20(kernel) => {
                let ue = SVector::<f64, 60>::from_column_slice(local_displacement);
                kernel.stress_samples(&ue)
            }
        }
    }
}
