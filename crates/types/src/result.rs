use serde::{Deserialize, Serialize};

use crate::mesh::{ElemId, NodeId};

/// Raw stress value sampled at a point of an element reference triangle.
///
/// The storage format keeps only these source quantities; `sigma_z` and
/// `von_mises` are derived on load from the model material and plane model.
#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
pub struct StressValue {
    /// Reference-triangle coordinates `(L2, L3)`; `L1 = 1 - L2 - L3`.
    pub local: [f64; 2],
    /// `[sigma_x, sigma_y, tau_xy]`.
    pub stress: [f64; 3],
}

/// Stress sample with derived values for display and post-processing.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct StressSample {
    pub local: [f64; 2],
    /// `[sigma_x, sigma_y, tau_xy]`.
    pub stress: [f64; 3],
    /// Out-of-plane stress; non-zero for plane strain only.
    pub sigma_z: f64,
    pub von_mises: f64,
}

/// Element stress result. A linear triangle has one constant sample; a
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
    pub displacements: Vec<f64>,
    pub reactions: Vec<f64>,
    pub stresses: Vec<ElementStress>,
    pub max_displacement: f64,
    pub max_residual: f64,
}

impl SolveResult {
    pub fn displacement(&self, node: NodeId, component: usize) -> f64 {
        self.displacements[node.index() * 2 + component]
    }

    pub fn reaction(&self, node: NodeId, component: usize) -> f64 {
        self.reactions[node.index() * 2 + component]
    }

    pub fn max_von_mises(&self) -> f64 {
        self.stresses
            .iter()
            .map(ElementStress::max_von_mises)
            .fold(0.0_f64, f64::max)
    }
}

/// Von Mises stress from the in-plane components and the out-of-plane stress.
pub fn von_mises_stress(sx: f64, sy: f64, txy: f64, sz: f64) -> f64 {
    (0.5 * ((sx - sy).powi(2) + (sy - sz).powi(2) + (sz - sx).powi(2)) + 3.0 * txy * txy)
        .max(0.0)
        .sqrt()
}
