use nalgebra::{Matrix3, Matrix6, SMatrix, SVector};

use crate::error::FemError;
use crate::material::{Analysis, Material, MaterialExt};
use crate::mesh::{MeshError, tet10_shape_derivatives};
use crate::result::StressValue;

pub type Tet10BMatrix = SMatrix<f64, 6, 30>;
pub type Tet10KMatrix = SMatrix<f64, 30, 30>;

/// Barycentric reference coordinates `[L2, L3, L4]` of the ten Tet10 nodes in
/// local node order `(vertices 0..3, edge midpoints 4..9)`.
pub const TET10_NODE_LOCALS: [[f64; 3]; 10] = [
    [0.0, 0.0, 0.0],
    [1.0, 0.0, 0.0],
    [0.0, 1.0, 0.0],
    [0.0, 0.0, 1.0],
    [0.5, 0.0, 0.0],
    [0.5, 0.5, 0.0],
    [0.0, 0.5, 0.0],
    [0.0, 0.0, 0.5],
    [0.5, 0.0, 0.5],
    [0.0, 0.5, 0.5],
];

// Four-point symmetric Gauss rule on the reference tetrahedron, exact for
// degree-2 polynomials. Weights sum to the reference tetrahedron volume 1/6.
const A: f64 = 0.5854101966249685; // (1 + 3 / sqrt(5)) / 4
const B: f64 = 0.1381966011250105; // (1 - 1 / sqrt(5)) / 4
const GAUSS_POINTS: [([f64; 4], f64); 4] = [
    ([A, B, B, B], 1.0 / 24.0),
    ([B, A, B, B], 1.0 / 24.0),
    ([B, B, A, B], 1.0 / 24.0),
    ([B, B, B, A], 1.0 / 24.0),
];

/// Ten-node quadratic tetrahedron (T10), isoparametric formulation.
///
/// The first four local nodes are the vertices and nodes 4..9 are the edge
/// midpoints in `(0-1, 1-2, 2-0, 0-3, 1-3, 2-3)` order. For straight-sided
/// elements the Jacobian is constant and the four-point quadrature integrates
/// the quadratic stiffness integrand exactly; curved midside placement is also
/// accepted while the mapping stays valid.
#[derive(Clone, Copy, Debug)]
pub struct Tet10Kernel {
    element_index: usize,
    coords: [[f64; 3]; 10],
    pub d: Matrix6<f64>,
}

impl Tet10Kernel {
    pub fn new(
        element_index: usize,
        coords: [[f64; 3]; 10],
        material: &Material,
        analysis: Analysis,
    ) -> Result<Self, FemError> {
        if !analysis.is_3d() {
            return Err(FemError::AnalysisMismatch(
                "a quadratic tetrahedron element requires a 3D analysis".to_owned(),
            ));
        }
        let kernel = Self {
            element_index,
            coords,
            d: material.d_matrix_solid()?,
        };

        // Reject inverted or collapsed mappings up front at integration,
        // stress sampling and characteristic points.
        for (l, _) in GAUSS_POINTS {
            kernel.b_matrix(l)?;
        }
        for local in TET10_NODE_LOCALS {
            kernel.b_matrix([
                1.0 - local[0] - local[1] - local[2],
                local[0],
                local[1],
                local[2],
            ])?;
        }
        for l in [[0.25; 4], [1.0 / 3.0, 1.0 / 3.0, 1.0 / 3.0, 0.0]] {
            kernel.b_matrix(l)?;
        }

        Ok(kernel)
    }

    /// Strain-displacement matrix and signed Jacobian determinant at
    /// barycentric coordinates `l = [L1, L2, L3, L4]`.
    fn b_matrix(&self, l: [f64; 4]) -> Result<(Tet10BMatrix, f64), FemError> {
        let derivatives = tet10_shape_derivatives(l);
        let mut xu = 0.0;
        let mut xv = 0.0;
        let mut xw = 0.0;
        let mut yu = 0.0;
        let mut yv = 0.0;
        let mut yw = 0.0;
        let mut zu = 0.0;
        let mut zv = 0.0;
        let mut zw = 0.0;
        for i in 0..10 {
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

        let mut b = Tet10BMatrix::zeros();
        for i in 0..10 {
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

    pub fn stiffness(&self) -> Result<Tet10KMatrix, FemError> {
        let mut k = Tet10KMatrix::zeros();
        for (l, weight) in GAUSS_POINTS {
            let (b, det) = self.b_matrix(l)?;
            k += b.transpose() * self.d * b * (weight * det.abs());
        }
        Ok(k)
    }

    pub fn stress(
        &self,
        l: [f64; 4],
        local_displacement: &SVector<f64, 30>,
    ) -> Result<SVector<f64, 6>, FemError> {
        let (b, _) = self.b_matrix(l)?;
        Ok(self.d * b * local_displacement)
    }

    /// Evaluate stress at each of the ten element nodes. For straight-sided
    /// Tet10 the stress field is linear, so these nodal samples fully describe
    /// it.
    pub fn stress_samples(
        &self,
        local_displacement: &SVector<f64, 30>,
    ) -> Result<Vec<StressValue>, FemError> {
        let mut samples = Vec::with_capacity(10);
        for local in TET10_NODE_LOCALS {
            let l = [
                1.0 - local[0] - local[1] - local[2],
                local[0],
                local[1],
                local[2],
            ];
            let stress = self.stress(l, local_displacement)?;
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
