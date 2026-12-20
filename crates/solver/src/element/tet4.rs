use nalgebra::{Matrix3, Matrix6, SMatrix, SVector};

use crate::error::FemError;
use crate::material::{Analysis, Material, MaterialExt};
use crate::mesh::MeshError;
use crate::result::StressValue;

pub type Tet4BMatrix = SMatrix<f64, 6, 12>;
pub type Tet4KMatrix = SMatrix<f64, 12, 12>;

/// Linear four-node tetrahedron (constant strain, linear displacement).
///
/// Strain and stress are constant over the element, so one sample at the
/// centroid fully describes the solution. Both positive and negative node
/// orientation are accepted; the signed Jacobian keeps the physical strain
/// consistent while the stiffness uses the positive volume.
#[derive(Clone, Copy, Debug)]
pub struct Tet4Kernel {
    pub volume: f64,
    pub b: Tet4BMatrix,
    pub d: Matrix6<f64>,
}

impl Tet4Kernel {
    pub fn new(
        element_index: usize,
        coords: [[f64; 3]; 4],
        material: &Material,
        analysis: Analysis,
    ) -> Result<Self, FemError> {
        if !analysis.is_3d() {
            return Err(FemError::AnalysisMismatch(
                "a tetrahedron element requires a 3D analysis".to_owned(),
            ));
        }

        let origin = coords[0];
        let e1 = sub(coords[1], origin);
        let e2 = sub(coords[2], origin);
        let e3 = sub(coords[3], origin);
        let jacobian = Matrix3::from_columns(&[
            nalgebra::Vector3::from(e1),
            nalgebra::Vector3::from(e2),
            nalgebra::Vector3::from(e3),
        ]);
        let six_volume = jacobian.determinant();
        let max_edge = max_edge_length(&coords);
        let tolerance = 1e-12 * max_edge.max(1e-15).powi(3);
        if !six_volume.is_finite() || six_volume.abs() <= tolerance {
            return Err(MeshError::DegenerateElement {
                element: element_index,
            }
            .into());
        }

        let Some(inverse) = jacobian.try_inverse() else {
            return Err(MeshError::DegenerateElement {
                element: element_index,
            }
            .into());
        };

        // Gradients of the four barycentric shape functions with respect to
        // physical coordinates. Node 0 is the reference origin, so its
        // gradient is minus the sum of the other three.
        let g1 = row_to_array(&inverse, 0);
        let g2 = row_to_array(&inverse, 1);
        let g3 = row_to_array(&inverse, 2);
        let g0 = [
            -g1[0] - g2[0] - g3[0],
            -g1[1] - g2[1] - g3[1],
            -g1[2] - g2[2] - g3[2],
        ];
        let gradients = [g0, g1, g2, g3];

        let mut b = Tet4BMatrix::zeros();
        for (node, gradient) in gradients.iter().enumerate() {
            let [gx, gy, gz] = *gradient;
            let col = 3 * node;
            // Strain order: [ex, ey, ez, gxy, gyz, gzx]; DOF order per node:
            // [ux, uy, uz].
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

        let d = material.d_matrix_solid()?;
        Ok(Self {
            volume: six_volume.abs() / 6.0,
            b,
            d,
        })
    }

    pub fn stiffness(&self) -> Tet4KMatrix {
        self.b.transpose() * self.d * self.b * self.volume
    }

    pub fn stress(&self, local_displacement: &SVector<f64, 12>) -> SVector<f64, 6> {
        self.d * self.b * local_displacement
    }

    /// Constant stress is reported once at the reference centroid
    /// `(L2, L3, L4) = (1/4, 1/4, 1/4)`.
    pub fn stress_samples(&self, local_displacement: &SVector<f64, 12>) -> Vec<StressValue> {
        let stress = self.stress(local_displacement);
        vec![StressValue {
            local: [0.25, 0.25, 0.25],
            stress: [
                stress[0], stress[1], stress[2], stress[3], stress[4], stress[5],
            ],
        }]
    }
}

fn sub(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}

fn max_edge_length(coords: &[[f64; 3]; 4]) -> f64 {
    let mut max = 0.0_f64;
    for i in 0..4 {
        for j in 0..i {
            let d = sub(coords[i], coords[j]);
            max = max.max((d[0] * d[0] + d[1] * d[1] + d[2] * d[2]).sqrt());
        }
    }
    max
}

fn row_to_array(matrix: &Matrix3<f64>, row: usize) -> [f64; 3] {
    [matrix[(row, 0)], matrix[(row, 1)], matrix[(row, 2)]]
}
