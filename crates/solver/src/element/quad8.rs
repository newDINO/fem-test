use nalgebra::{Matrix3, SMatrix, SVector};

use crate::error::FemError;
use crate::material::{Analysis, Material, MaterialExt, PlaneModel, Section, SectionExt};
use crate::mesh::{MeshError, quad8_shape_derivatives};
use crate::result::StressValue;

pub type Quad8BMatrix = SMatrix<f64, 3, 16>;
pub type Quad8KMatrix = SMatrix<f64, 16, 16>;

/// Reference-square coordinates of the eight Quad8 nodes in local order:
/// four vertices followed by edge midpoints `(0-1, 1-2, 2-3, 3-0)`.
pub const QUAD8_NODE_LOCALS: [[f64; 2]; 8] = [
    [-1.0, -1.0],
    [1.0, -1.0],
    [1.0, 1.0],
    [-1.0, 1.0],
    [0.0, -1.0],
    [1.0, 0.0],
    [0.0, 1.0],
    [-1.0, 0.0],
];

// 3x3 Gauss-Legendre rule on [-1, 1]^2, exact for degree 5 per direction.
const A: f64 = 0.774_596_669_241_483_4;
const GAUSS_POINTS: [f64; 3] = [-A, 0.0, A];
const GAUSS_WEIGHTS: [f64; 3] = [5.0 / 9.0, 8.0 / 9.0, 5.0 / 9.0];

/// Eight-node quadratic serendipity quadrilateral (Q8), isoparametric plane
/// element. Stiffness uses full 3x3 Gauss integration; stresses are sampled at
/// the eight element nodes.
#[derive(Clone, Copy, Debug)]
pub struct Quad8Kernel {
    element_index: usize,
    coords: [[f64; 2]; 8],
    pub d: Matrix3<f64>,
    plane_model: PlaneModel,
    material: Material,
    thickness_factor: f64,
}

impl Quad8Kernel {
    pub fn new(
        element_index: usize,
        coords: [[f64; 3]; 8],
        material: &Material,
        section: &Section,
        analysis: Analysis,
    ) -> Result<Self, FemError> {
        let Some(plane_model) = analysis.plane_model() else {
            return Err(FemError::AnalysisMismatch(
                "a quadratic quadrilateral element requires a plane analysis".to_owned(),
            ));
        };
        let kernel = Self {
            element_index,
            coords: coords.map(|p| [p[0], p[1]]),
            d: material.d_matrix_plane(plane_model),
            plane_model,
            material: *material,
            thickness_factor: section.thickness_factor(plane_model),
        };

        for eta in GAUSS_POINTS {
            for xi in GAUSS_POINTS {
                kernel.b_matrix(xi, eta)?;
            }
        }
        for [xi, eta] in QUAD8_NODE_LOCALS {
            kernel.b_matrix(xi, eta)?;
        }
        kernel.b_matrix(0.0, 0.0)?;

        Ok(kernel)
    }

    /// Strain-displacement matrix and signed Jacobian determinant at the
    /// reference point `(xi, eta)`.
    fn b_matrix(&self, xi: f64, eta: f64) -> Result<(Quad8BMatrix, f64), FemError> {
        let (du, dv) = quad8_shape_derivatives(xi, eta);
        let mut xu = 0.0;
        let mut xv = 0.0;
        let mut yu = 0.0;
        let mut yv = 0.0;
        for i in 0..8 {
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

        let mut bmat = Quad8BMatrix::zeros();
        for i in 0..8 {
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

    pub fn stiffness(&self) -> Result<Quad8KMatrix, FemError> {
        let mut k = Quad8KMatrix::zeros();
        for (j, eta) in GAUSS_POINTS.into_iter().enumerate() {
            for (i, xi) in GAUSS_POINTS.into_iter().enumerate() {
                let weight = GAUSS_WEIGHTS[i] * GAUSS_WEIGHTS[j];
                let (bmat, det) = self.b_matrix(xi, eta)?;
                let db = self.d * bmat;
                k += bmat.transpose() * db * (self.thickness_factor * weight * det.abs());
            }
        }
        Ok(k)
    }

    fn full_stress(&self, in_plane: SVector<f64, 3>) -> [f64; 6] {
        [
            in_plane[0],
            in_plane[1],
            self.material
                .sigma_z(self.plane_model, [in_plane[0], in_plane[1], in_plane[2]]),
            in_plane[2],
            0.0,
            0.0,
        ]
    }

    /// In-plane stress at reference coordinates `(xi, eta)`.
    pub fn stress(
        &self,
        local: [f64; 2],
        local_displacement: &SVector<f64, 16>,
    ) -> Result<SVector<f64, 3>, FemError> {
        let (bmat, _) = self.b_matrix(local[0], local[1])?;
        Ok(self.d * bmat * local_displacement)
    }

    /// Evaluate stress at each of the eight element nodes.
    pub fn stress_samples(
        &self,
        local_displacement: &SVector<f64, 16>,
    ) -> Result<Vec<StressValue>, FemError> {
        let mut samples = Vec::with_capacity(8);
        for local in QUAD8_NODE_LOCALS {
            let stress = self.full_stress(self.stress(local, local_displacement)?);
            samples.push(StressValue {
                local: [local[0], local[1], 0.0],
                stress,
            });
        }
        Ok(samples)
    }
}
