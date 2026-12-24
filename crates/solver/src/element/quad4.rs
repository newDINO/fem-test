use nalgebra::{Matrix3, SMatrix, SVector};

use crate::error::FemError;
use crate::material::{Analysis, Material, MaterialExt, PlaneModel, Section, SectionExt};
use crate::mesh::{MeshError, quad4_shape_derivatives};
use crate::result::StressValue;

pub type Quad4BMatrix = SMatrix<f64, 3, 8>;
pub type Quad4KMatrix = SMatrix<f64, 8, 8>;

/// Reference-square coordinates of the four Quad4 nodes in local order:
/// `(-1,-1)`, `(1,-1)`, `(1,1)`, `(-1,1)`.
pub const QUAD4_NODE_LOCALS: [[f64; 2]; 4] = [[-1.0, -1.0], [1.0, -1.0], [1.0, 1.0], [-1.0, 1.0]];

// 2x2 Gauss-Legendre rule on [-1, 1]^2; weights sum to the reference area 4.
const A: f64 = 0.577_350_269_189_625_7;
const GAUSS_POINTS: [([f64; 2], f64); 4] = [
    ([-A, -A], 1.0),
    ([A, -A], 1.0),
    ([A, A], 1.0),
    ([-A, A], 1.0),
];

/// Four-node bilinear quadrilateral (Q4), isoparametric plane element.
///
/// Both square and general convex quadrilaterals are supported as long as the
/// mapping has a consistently oriented Jacobian. Stiffness uses full 2x2
/// Gauss integration; stresses are sampled at the four element nodes.
#[derive(Clone, Copy, Debug)]
pub struct Quad4Kernel {
    element_index: usize,
    coords: [[f64; 2]; 4],
    pub d: Matrix3<f64>,
    plane_model: PlaneModel,
    material: Material,
    thickness_factor: f64,
}

impl Quad4Kernel {
    pub fn new(
        element_index: usize,
        coords: [[f64; 3]; 4],
        material: &Material,
        section: &Section,
        analysis: Analysis,
    ) -> Result<Self, FemError> {
        let Some(plane_model) = analysis.plane_model() else {
            return Err(FemError::AnalysisMismatch(
                "a quadrilateral element requires a plane analysis".to_owned(),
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

        for ([xi, eta], _) in GAUSS_POINTS {
            kernel.b_matrix(xi, eta)?;
        }
        for [xi, eta] in QUAD4_NODE_LOCALS {
            kernel.b_matrix(xi, eta)?;
        }
        kernel.b_matrix(0.0, 0.0)?;

        Ok(kernel)
    }

    /// Strain-displacement matrix and signed Jacobian determinant at the
    /// reference point `(xi, eta)`.
    fn b_matrix(&self, xi: f64, eta: f64) -> Result<(Quad4BMatrix, f64), FemError> {
        let (du, dv) = quad4_shape_derivatives(xi, eta);
        let mut xu = 0.0;
        let mut xv = 0.0;
        let mut yu = 0.0;
        let mut yv = 0.0;
        for i in 0..4 {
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

        let mut bmat = Quad4BMatrix::zeros();
        for i in 0..4 {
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

    pub fn stiffness(&self) -> Result<Quad4KMatrix, FemError> {
        let mut k = Quad4KMatrix::zeros();
        for ([xi, eta], weight) in GAUSS_POINTS {
            let (bmat, det) = self.b_matrix(xi, eta)?;
            let db = self.d * bmat;
            k += bmat.transpose() * db * (self.thickness_factor * weight * det.abs());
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
        local_displacement: &SVector<f64, 8>,
    ) -> Result<SVector<f64, 3>, FemError> {
        let (bmat, _) = self.b_matrix(local[0], local[1])?;
        Ok(self.d * bmat * local_displacement)
    }

    /// Evaluate stress at each of the four element nodes.
    pub fn stress_samples(
        &self,
        local_displacement: &SVector<f64, 8>,
    ) -> Result<Vec<StressValue>, FemError> {
        let mut samples = Vec::with_capacity(4);
        for local in QUAD4_NODE_LOCALS {
            let stress = self.full_stress(self.stress(local, local_displacement)?);
            samples.push(StressValue {
                local: [local[0], local[1], 0.0],
                stress,
            });
        }
        Ok(samples)
    }
}
