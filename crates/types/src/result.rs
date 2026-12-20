use serde::{Deserialize, Serialize};

use crate::mesh::{ElemId, NodeId};

/// Stress components use the Voigt order
/// `[sigma_x, sigma_y, sigma_z, tau_xy, tau_yz, tau_zx]`.
pub type Stress = [f64; 6];

/// Raw stress value sampled at a point of an element reference domain.
///
/// `local` is `[L2, L3, 0]` for triangles (`L1 = 1 - L2 - L3`) and
/// `[L2, L3, L4]` for tetrahedra (`L1 = 1 - L2 - L3 - L4`).
#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
pub struct StressValue {
    pub local: [f64; 3],
    pub stress: Stress,
}

/// Stress sample with derived values for display and post-processing.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct StressSample {
    pub local: [f64; 3],
    pub stress: Stress,
    pub von_mises: f64,
}

impl StressSample {
    /// Out-of-plane stress. Zero for plane stress and the third component for
    /// three-dimensional stress.
    pub fn sigma_z(&self) -> f64 {
        self.stress[2]
    }
}

/// Element stress result. A linear element has one constant sample; a
/// quadratic triangle has several samples in local node order or at arbitrary
/// reference points.
#[derive(Clone, Debug, PartialEq)]
pub struct ElementStress {
    pub element: ElemId,
    pub samples: Vec<StressSample>,
}

impl ElementStress {
    pub fn max_von_mises(&self) -> f64 {
        self.samples
            .iter()
            .map(|sample| sample.von_mises)
            .fold(0.0_f64, f64::max)
    }
}

#[derive(Clone, Debug, PartialEq)]
pub struct SolveResult {
    /// Flat displacement vector with `dofs_per_node` entries per node:
    /// `[ux, uy]` in 2D and `[ux, uy, uz]` in 3D.
    pub displacements: Vec<f64>,
    pub reactions: Vec<f64>,
    /// Number of scalar DOFs per node, needed to interpret the flat vectors.
    pub dofs_per_node: usize,
    pub stresses: Vec<ElementStress>,
    pub max_displacement: f64,
    pub max_residual: f64,
}

impl SolveResult {
    pub fn displacement(&self, node: NodeId, component: usize) -> f64 {
        self.displacements[node.index() * self.dofs_per_node + component]
    }

    pub fn reaction(&self, node: NodeId, component: usize) -> f64 {
        self.reactions[node.index() * self.dofs_per_node + component]
    }

    pub fn max_von_mises(&self) -> f64 {
        self.stresses
            .iter()
            .map(ElementStress::max_von_mises)
            .fold(0.0_f64, f64::max)
    }
}

/// Von Mises equivalent stress from the six Voigt components.
pub fn von_mises_stress(stress: Stress) -> f64 {
    let [sx, sy, sz, txy, tyz, tzx] = stress;
    (0.5 * ((sx - sy).powi(2) + (sy - sz).powi(2) + (sz - sx).powi(2))
        + 3.0 * (txy * txy + tyz * tyz + tzx * tzx))
        .max(0.0)
        .sqrt()
}
