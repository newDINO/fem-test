use nalgebra::{Matrix3, Matrix6, SMatrix, SVector};

use crate::error::FemError;
use crate::material::{Analysis, Material, MaterialExt};
use crate::mesh::{MeshError, hex20_shape_derivatives};
use crate::result::StressValue;

pub type Hex20BMatrix = SMatrix<f64, 6, 60>;
pub type Hex20KMatrix = SMatrix<f64, 60, 60>;

/// Reference-cube coordinates of the twenty Hex20 nodes in local order:
/// eight vertices followed by the twelve edge midpoints in `HEX_EDGES` order.
pub const HEX20_NODE_LOCALS: [[f64; 3]; 20] = [
    [-1.0, -1.0, -1.0],
    [1.0, -1.0, -1.0],
    [1.0, 1.0, -1.0],
    [-1.0, 1.0, -1.0],
    [-1.0, -1.0, 1.0],
    [1.0, -1.0, 1.0],
    [1.0, 1.0, 1.0],
    [-1.0, 1.0, 1.0],
    [0.0, -1.0, -1.0],
    [1.0, 0.0, -1.0],
    [0.0, 1.0, -1.0],
    [-1.0, 0.0, -1.0],
    [0.0, -1.0, 1.0],
    [1.0, 0.0, 1.0],
    [0.0, 1.0, 1.0],
    [-1.0, 0.0, 1.0],
    [-1.0, -1.0, 0.0],
    [1.0, -1.0, 0.0],
    [1.0, 1.0, 0.0],
    [-1.0, 1.0, 0.0],
];

// 3x3x3 Gauss-Legendre rule on [-1, 1]^3, exact for degree 5 per direction.
const A: f64 = 0.774_596_669_241_483_4;
const GAUSS_POINTS: [f64; 3] = [-A, 0.0, A];
const GAUSS_WEIGHTS: [f64; 3] = [5.0 / 9.0, 8.0 / 9.0, 5.0 / 9.0];

/// Twenty-node quadratic serendipity hexahedron (H20), isoparametric solid
/// element. Stiffness uses full 3x3x3 Gauss integration; stresses are sampled
/// at the twenty element nodes.
#[derive(Clone, Copy, Debug)]
pub struct Hex20Kernel {
    element_index: usize,
    coords: [[f64; 3]; 20],
    pub d: Matrix6<f64>,
}

impl Hex20Kernel {
    pub fn new(
        element_index: usize,
        coords: [[f64; 3]; 20],
        material: &Material,
        analysis: Analysis,
    ) -> Result<Self, FemError> {
        if !analysis.is_3d() {
            return Err(FemError::AnalysisMismatch(
                "a quadratic hexahedron element requires a 3D analysis".to_owned(),
            ));
        }
        let kernel = Self {
            element_index,
            coords,
            d: material.d_matrix_solid()?,
        };

        for zeta in GAUSS_POINTS {
            for eta in GAUSS_POINTS {
                for xi in GAUSS_POINTS {
                    kernel.b_matrix([xi, eta, zeta])?;
                }
            }
        }
        for local in HEX20_NODE_LOCALS {
            kernel.b_matrix(local)?;
        }
        kernel.b_matrix([0.0; 3])?;

        Ok(kernel)
    }

    /// Strain-displacement matrix and signed Jacobian determinant at reference
    /// coordinates `(xi, eta, zeta)`.
    fn b_matrix(&self, local: [f64; 3]) -> Result<(Hex20BMatrix, f64), FemError> {
        let derivatives = hex20_shape_derivatives(local);
        let mut xu = 0.0;
        let mut xv = 0.0;
        let mut xw = 0.0;
        let mut yu = 0.0;
        let mut yv = 0.0;
        let mut yw = 0.0;
        let mut zu = 0.0;
        let mut zv = 0.0;
        let mut zw = 0.0;
        for i in 0..20 {
            let [dr, ds, dt] = derivatives[i];
            let [x, y, z] = self.coords[i];
            xu += x * dr;
            xv += x * ds;
            xw += x * dt;
            yu += y * dr;
            yv += y * ds;
            yw += y * dt;
            zu += z * dr;
            zv += z * ds;
            zw += z * dt;
        }

        let jacobian = Matrix3::new(xu, xv, xw, yu, yv, yw, zu, zv, zw);
        let det = jacobian.determinant();
        if !det.is_finite() || det.abs() <= f64::EPSILON {
            return Err(MeshError::DegenerateElement {
                element: self.element_index,
            }
            .into());
        }
        let Some(inverse) = jacobian.try_inverse() else {
            return Err(MeshError::DegenerateElement {
                element: self.element_index,
            }
            .into());
        };
        let inverse_transpose = inverse.transpose();

        let mut b = Hex20BMatrix::zeros();
        for i in 0..20 {
            let ref_gradient = derivatives[i];
            let gradient = inverse_transpose
                * nalgebra::Vector3::new(ref_gradient[0], ref_gradient[1], ref_gradient[2]);
            let [gx, gy, gz] = [gradient[0], gradient[1], gradient[2]];
            let col = 3 * i;
            b[(0, col)] = gx;
            b[(1, col + 1)] = gy;
            b[(2, col + 2)] = gz;
            b[(3, col)] = gy;
            b[(3, col + 1)] = gx;
            b[(4, col + 1)] = gz;
            b[(4, col + 2)] = gy;
            b[(5, col)] = gz;
            b[(5, col + 2)] = gx;
        }
        Ok((b, det))
    }

    pub fn stiffness(&self) -> Result<Hex20KMatrix, FemError> {
        let mut k = Hex20KMatrix::zeros();
        for (l, zeta) in GAUSS_POINTS.into_iter().enumerate() {
            for (j, eta) in GAUSS_POINTS.into_iter().enumerate() {
                for (i, xi) in GAUSS_POINTS.into_iter().enumerate() {
                    let weight = GAUSS_WEIGHTS[i] * GAUSS_WEIGHTS[j] * GAUSS_WEIGHTS[l];
                    let (b, det) = self.b_matrix([xi, eta, zeta])?;
                    k += b.transpose() * self.d * b * (weight * det.abs());
                }
            }
        }
        Ok(k)
    }

    /// Stress at reference coordinates `(xi, eta, zeta)`.
    pub fn stress(
        &self,
        local: [f64; 3],
        local_displacement: &SVector<f64, 60>,
    ) -> Result<SVector<f64, 6>, FemError> {
        let (b, _) = self.b_matrix(local)?;
        Ok(self.d * b * local_displacement)
    }

    /// Evaluate stress at each of the twenty element nodes.
    pub fn stress_samples(
        &self,
        local_displacement: &SVector<f64, 60>,
    ) -> Result<Vec<StressValue>, FemError> {
        let mut samples = Vec::with_capacity(20);
        for local in HEX20_NODE_LOCALS {
            let stress = self.stress(local, local_displacement)?;
            samples.push(StressValue {
                local,
                stress: [
                    stress[0], stress[1], stress[2], stress[3], stress[4], stress[5],
                ],
            });
        }
        Ok(samples)
    }
}
