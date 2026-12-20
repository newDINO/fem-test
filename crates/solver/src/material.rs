use nalgebra::{Matrix3, Matrix6};

pub use fem_types::material::{AnisotropicMaterial, IsotropicMaterial, Material, MaterialId};
pub use fem_types::model::{Analysis, PlaneModel};
pub use fem_types::section::{Section, SectionAssignment, SectionId};

use crate::error::FemError;

/// Solver-side material behavior: validation errors and plane/solid
/// constitutive matrices. The plain parameters live in `fem-types`.
pub trait MaterialExt {
    fn validate(&self, analysis: Analysis) -> Result<(), FemError>;
    /// Plane stress / plane strain stiffness (`[sx, sy, txy] = D [ex, ey, gxy]`).
    fn d_matrix_plane(&self, plane_model: PlaneModel) -> Matrix3<f64>;
    /// Three-dimensional stiffness using Voigt order
    /// `[ex, ey, ez, gxy, gyz, gzx]` and
    /// `[sx, sy, sz, txy, tyz, tzx]`.
    fn d_matrix_solid(&self) -> Result<Matrix6<f64>, FemError>;
}

impl MaterialExt for Material {
    fn validate(&self, analysis: Analysis) -> Result<(), FemError> {
        match self {
            Material::Isotropic(material) => {
                if !material.youngs_modulus.is_finite() || material.youngs_modulus <= 0.0 {
                    return Err(FemError::InvalidMaterial(
                        "E must be finite and greater than zero".to_owned(),
                    ));
                }
                if !material.poisson_ratio.is_finite()
                    || material.poisson_ratio <= -1.0
                    || material.poisson_ratio >= 0.5
                {
                    return Err(FemError::InvalidMaterial(
                        "ν must satisfy -1 < ν < 0.5".to_owned(),
                    ));
                }
                Ok(())
            }
            Material::Anisotropic(material) => {
                let Some(plane_model) = analysis.plane_model() else {
                    return Err(FemError::InvalidMaterial(
                        "three-dimensional analysis currently supports only isotropic materials"
                            .to_owned(),
                    ));
                };
                if material.plane_model != plane_model {
                    return Err(FemError::InvalidMaterial(format!(
                        "anisotropic stiffness was defined for {:?} but the model uses {:?}",
                        material.plane_model, plane_model
                    )));
                }
                validate_stiffness(material)
            }
        }
    }

    fn d_matrix_plane(&self, plane_model: PlaneModel) -> Matrix3<f64> {
        match self {
            Material::Isotropic(material) => {
                let e = material.youngs_modulus;
                let nu = material.poisson_ratio;
                match plane_model {
                    PlaneModel::PlaneStress => {
                        let c = e / (1.0 - nu * nu);
                        Matrix3::new(
                            c,
                            c * nu,
                            0.0,
                            c * nu,
                            c,
                            0.0,
                            0.0,
                            0.0,
                            c * (1.0 - nu) * 0.5,
                        )
                    }
                    PlaneModel::PlaneStrain => {
                        let c = e / ((1.0 + nu) * (1.0 - 2.0 * nu));
                        Matrix3::new(
                            c * (1.0 - nu),
                            c * nu,
                            0.0,
                            c * nu,
                            c * (1.0 - nu),
                            0.0,
                            0.0,
                            0.0,
                            c * (1.0 - 2.0 * nu) * 0.5,
                        )
                    }
                }
            }
            Material::Anisotropic(material) => {
                let c = &material.stiffness;
                Matrix3::new(
                    c[0][0], c[0][1], c[0][2], c[1][0], c[1][1], c[1][2], c[2][0], c[2][1], c[2][2],
                )
            }
        }
    }

    fn d_matrix_solid(&self) -> Result<Matrix6<f64>, FemError> {
        match self {
            Material::Isotropic(material) => {
                let e = material.youngs_modulus;
                let nu = material.poisson_ratio;
                let lambda = e * nu / ((1.0 + nu) * (1.0 - 2.0 * nu));
                let mu = e / (2.0 * (1.0 + nu));
                let normal = lambda + 2.0 * mu;
                Ok(Matrix6::new(
                    normal, lambda, lambda, 0.0, 0.0, 0.0, lambda, normal, lambda, 0.0, 0.0, 0.0,
                    lambda, lambda, normal, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, mu, 0.0, 0.0, 0.0, 0.0,
                    0.0, 0.0, mu, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, mu,
                ))
            }
            Material::Anisotropic(_) => Err(FemError::InvalidMaterial(
                "three-dimensional analysis currently supports only isotropic materials".to_owned(),
            )),
        }
    }
}

/// Check that a general stiffness is a usable linear-elasticity matrix:
/// finite, symmetric and positive definite.
fn validate_stiffness(material: &AnisotropicMaterial) -> Result<(), FemError> {
    let c = &material.stiffness;
    for row in c {
        for value in row {
            if !value.is_finite() {
                return Err(FemError::InvalidMaterial(
                    "stiffness entries must be finite".to_owned(),
                ));
            }
        }
    }
    if material.sigma_z_row.iter().any(|value| !value.is_finite()) {
        return Err(FemError::InvalidMaterial(
            "sigma_z row entries must be finite".to_owned(),
        ));
    }

    let scale = c
        .iter()
        .flatten()
        .fold(0.0_f64, |scale, value| scale.max(value.abs()));
    for i in 0..3 {
        for j in 0..i {
            if (c[i][j] - c[j][i]).abs() > 1e-9 * scale {
                return Err(FemError::InvalidMaterial(
                    "stiffness matrix must be symmetric".to_owned(),
                ));
            }
        }
    }

    // Sylvester's criterion: a symmetric matrix is positive definite iff all
    // leading principal minors are positive.
    let minor_2 = c[0][0] * c[1][1] - c[0][1] * c[1][0];
    let determinant = c[0][0] * (c[1][1] * c[2][2] - c[1][2] * c[2][1])
        - c[0][1] * (c[1][0] * c[2][2] - c[1][2] * c[2][0])
        + c[0][2] * (c[1][0] * c[2][1] - c[1][1] * c[2][0]);
    if c[0][0] <= 0.0 || minor_2 <= 0.0 || determinant <= 0.0 {
        return Err(FemError::InvalidMaterial(
            "stiffness matrix must be positive definite".to_owned(),
        ));
    }

    Ok(())
}

/// Solver-side section behavior: thickness validation and the factor used by
/// the plane stiffness integral.
pub trait SectionExt {
    fn validate(&self, analysis: Analysis) -> Result<(), FemError>;
    fn thickness_factor(&self, plane_model: PlaneModel) -> f64;
}

impl SectionExt for Section {
    fn validate(&self, analysis: Analysis) -> Result<(), FemError> {
        if analysis.plane_model() == Some(PlaneModel::PlaneStress)
            && (!self.thickness.is_finite() || self.thickness <= 0.0)
        {
            return Err(FemError::InvalidMaterial(
                "plane-stress section thickness must be finite and greater than zero".to_owned(),
            ));
        }
        Ok(())
    }

    fn thickness_factor(&self, plane_model: PlaneModel) -> f64 {
        match plane_model {
            PlaneModel::PlaneStress => self.thickness,
            PlaneModel::PlaneStrain => 1.0,
        }
    }
}
