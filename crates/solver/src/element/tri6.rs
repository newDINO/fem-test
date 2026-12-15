use nalgebra::{Matrix3, SMatrix, SVector};

use crate::error::FemError;
use crate::material::{Material, MaterialExt, PlaneModel, Section, SectionExt};
use crate::mesh::{MeshError, tri6_shape_derivatives};
use crate::result::StressValue;

pub type Tri6BMatrix = SMatrix<f64, 3, 12>;
pub type Tri6KMatrix = SMatrix<f64, 12, 12>;

/// Reference-triangle coordinates `(L2, L3)` of the six nodes in local order.
pub const TRI6_NODE_LOCALS: [[f64; 2]; 6] = [
    [0.0, 0.0],
    [1.0, 0.0],
    [0.0, 1.0],
    [0.5, 0.0],
    [0.5, 0.5],
    [0.0, 0.5],
];

/// Three-point Gauss rule on the reference triangle, exact for degree 2.
/// `u = L2`, `v = L3`, weights sum to the reference triangle area 1/2.
const GAUSS_POINTS: [[f64; 3]; 3] = [
    [1.0 / 6.0, 1.0 / 6.0, 1.0 / 6.0],
    [2.0 / 3.0, 1.0 / 6.0, 1.0 / 6.0],
    [1.0 / 6.0, 2.0 / 3.0, 1.0 / 6.0],
];

/// Six-node quadratic triangle (T6), isoparametric formulation.
///
/// For straight-sided elements the Jacobian is constant and the 3-point rule
/// integrates the quadratic stiffness integrand exactly. The same formulation
/// also accepts curved midside placement as long as the mapping stays valid.
#[derive(Clone, Copy, Debug)]
pub struct Tri6Kernel {
    element_index: usize,
    coords: [[f64; 2]; 6],
    pub d: Matrix3<f64>,
    thickness_factor: f64,
}

impl Tri6Kernel {
    pub fn new(
        element_index: usize,
        coords: [[f64; 2]; 6],
        material: &Material,
        section: &Section,
        plane_model: PlaneModel,
    ) -> Result<Self, FemError> {
        let kernel = Self {
            element_index,
            coords,
            d: material.d_matrix(plane_model),
            thickness_factor: section.thickness_factor(plane_model),
        };

        // Reject inverted or collapsed elements up front, at both integration
        // points and stress sampling points.
        for [u, v, _] in GAUSS_POINTS {
            kernel.b_matrix(u, v)?;
        }
        for [u, v] in TRI6_NODE_LOCALS {
            kernel.b_matrix(u, v)?;
        }

        Ok(kernel)
    }

    /// Strain-displacement matrix and signed Jacobian determinant at the
    /// reference point `(u, v)`.
    fn b_matrix(&self, u: f64, v: f64) -> Result<(Tri6BMatrix, f64), FemError> {
        let (du, dv) = tri6_shape_derivatives(u, v);
        let mut xu = 0.0;
        let mut xv = 0.0;
        let mut yu = 0.0;
        let mut yv = 0.0;
        for i in 0..6 {
            xu += du[i] * self.coords[i][0];
            xv += dv[i] * self.coords[i][0];
            yu += du[i] * self.coords[i][1];
            yv += dv[i] * self.coords[i][1];
        }

        let det = xu * yv - xv * yu;
        if !det.is_finite() || det.abs() <= f64::EPSILON {
            return Err(MeshError::DegenerateElement {
                element: self.element_index,
            }
            .into());
        }

        let mut bmat = Tri6BMatrix::zeros();
        for i in 0..6 {
            let dndx = (du[i] * yv - dv[i] * yu) / det;
            let dndy = (-du[i] * xv + dv[i] * xu) / det;
            let col = 2 * i;
            bmat[(0, col)] = dndx;
            bmat[(1, col + 1)] = dndy;
            bmat[(2, col)] = dndy;
            bmat[(2, col + 1)] = dndx;
        }
        Ok((bmat, det))
    }

    pub fn stiffness(&self) -> Result<Tri6KMatrix, FemError> {
        let mut k = Tri6KMatrix::zeros();
        for [u, v, weight] in GAUSS_POINTS {
            let (bmat, det) = self.b_matrix(u, v)?;
            let db = self.d * bmat;
            k += bmat.transpose() * db * (self.thickness_factor * weight * det.abs());
        }
        Ok(k)
    }

    /// Evaluate stress at each element node. For straight-sided T6 the stress
    /// field is linear, so these nodal samples fully describe it.
    pub fn stress_samples(
        &self,
        local_displacement: &SVector<f64, 12>,
    ) -> Result<Vec<StressValue>, FemError> {
        let mut samples = Vec::with_capacity(6);
        for local in TRI6_NODE_LOCALS {
            let (bmat, _) = self.b_matrix(local[0], local[1])?;
            let stress = self.d * bmat * local_displacement;
            samples.push(StressValue {
                local,
                stress: [stress[0], stress[1], stress[2]],
            });
        }
        Ok(samples)
    }
}
