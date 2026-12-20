use serde::{Deserialize, Serialize};

use crate::model::PlaneModel;

/// Stable index into the material library of a [`crate::Model`].
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, PartialOrd, Ord, Serialize, Deserialize)]
pub struct MaterialId(pub u32);

impl MaterialId {
    pub const fn index(self) -> usize {
        self.0 as usize
    }
}

/// Constitutive model. New material kinds (orthotropic, temperature dependent,
/// ...) become additional variants; the section and element-to-section
/// assignment do not change.
#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
pub enum Material {
    Isotropic(IsotropicMaterial),
    /// A general two-dimensional stiffness, for example from RVE
    /// homogenization. Currently only valid for plane analyses.
    Anisotropic(AnisotropicMaterial),
}

#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
pub struct IsotropicMaterial {
    /// Young's modulus. The number is unitless; the user must keep it
    /// consistent with the geometry and loads.
    pub youngs_modulus: f64,
    pub poisson_ratio: f64,
}

/// General (symmetric) plane stiffness.
///
/// The matrix uses the same Voigt convention as the solver:
/// `[σx, σy, τxy] = C [εx, εy, γxy]`, with the engineering shear strain
/// `γxy`. The solve-side validation requires `C` to be symmetric and positive
/// definite.
#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
pub struct AnisotropicMaterial {
    pub stiffness: [[f64; 3]; 3],
    /// Plane assumption the stiffness was obtained under; the model must use
    /// the same one.
    pub plane_model: PlaneModel,
    /// Row giving the out-of-plane stress from the in-plane stress under plane
    /// strain: `σz = sigma_z_row · [σx, σy, τxy]`. Ignored for plane stress.
    pub sigma_z_row: [f64; 3],
}

impl Default for IsotropicMaterial {
    fn default() -> Self {
        Self {
            youngs_modulus: 210_000.0,
            poisson_ratio: 0.3,
        }
    }
}

impl Default for Material {
    fn default() -> Self {
        Self::Isotropic(IsotropicMaterial::default())
    }
}

impl Material {
    pub const fn isotropic(youngs_modulus: f64, poisson_ratio: f64) -> Self {
        Self::Isotropic(IsotropicMaterial {
            youngs_modulus,
            poisson_ratio,
        })
    }

    /// A general stiffness. `sigma_z_row` is ignored under plane stress and
    /// maps the in-plane stress to `σz` under plane strain.
    pub const fn anisotropic(
        stiffness: [[f64; 3]; 3],
        plane_model: PlaneModel,
        sigma_z_row: [f64; 3],
    ) -> Self {
        Self::Anisotropic(AnisotropicMaterial {
            stiffness,
            plane_model,
            sigma_z_row,
        })
    }

    pub fn isotropic_material(&self) -> Option<&IsotropicMaterial> {
        match self {
            Self::Isotropic(material) => Some(material),
            Self::Anisotropic(_) => None,
        }
    }

    pub fn isotropic_material_mut(&mut self) -> Option<&mut IsotropicMaterial> {
        match self {
            Self::Isotropic(material) => Some(material),
            Self::Anisotropic(_) => None,
        }
    }

    pub fn anisotropic_material(&self) -> Option<&AnisotropicMaterial> {
        match self {
            Self::Anisotropic(material) => Some(material),
            Self::Isotropic(_) => None,
        }
    }

    /// Out-of-plane stress. Non-zero only for plane strain.
    pub fn sigma_z(&self, plane_model: PlaneModel, stress: [f64; 3]) -> f64 {
        match (self, plane_model) {
            (_, PlaneModel::PlaneStress) => 0.0,
            (Self::Isotropic(material), PlaneModel::PlaneStrain) => {
                material.poisson_ratio * (stress[0] + stress[1])
            }
            (Self::Anisotropic(material), PlaneModel::PlaneStrain) => {
                material.sigma_z_row[0] * stress[0]
                    + material.sigma_z_row[1] * stress[1]
                    + material.sigma_z_row[2] * stress[2]
            }
        }
    }
}
