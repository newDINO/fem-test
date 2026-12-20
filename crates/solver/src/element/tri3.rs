use nalgebra::{Matrix3, SMatrix, SVector};

use crate::error::FemError;
use crate::material::{Analysis, Material, MaterialExt, Section, SectionExt};
use crate::mesh::MeshError;
use crate::result::StressValue;

pub type Tri3BMatrix = SMatrix<f64, 3, 6>;
pub type Tri3KMatrix = SMatrix<f64, 6, 6>;

/// Constant-strain triangle (3-node triangle, CST).
#[derive(Clone, Copy, Debug)]
pub struct Tri3Kernel {
    pub area: f64,
    pub b: Tri3BMatrix,
    pub d: Matrix3<f64>,
    plane_model: crate::material::PlaneModel,
    material: Material,
    thickness_factor: f64,
}

impl Tri3Kernel {
    pub fn new(
        element_index: usize,
        coords: [[f64; 3]; 3],
        material: &Material,
        section: &Section,
        analysis: Analysis,
    ) -> Result<Self, FemError> {
        let Some(plane_model) = analysis.plane_model() else {
            return Err(FemError::AnalysisMismatch(
                "a triangle element requires a plane analysis".to_owned(),
            ));
        };
        let a = coords[0];
        let b = coords[1];
        let c = coords[2];
        let two_area = (b[0] - a[0]) * (c[1] - a[1]) - (c[0] - a[0]) * (b[1] - a[1]);

        if !two_area.is_finite() || two_area.abs() <= f64::EPSILON {
            return Err(MeshError::DegenerateElement {
                element: element_index,
            }
            .into());
        }

        // Keep the node order used by the mesh. Using the signed area here
        // makes B correct for both clockwise and counter-clockwise input while
        // the stiffness B^T D B remains positive semi-definite.
        let area = 0.5 * two_area.abs();
        let inv_two_area = 1.0 / two_area;
        let (x1, y1) = (a[0], a[1]);
        let (x2, y2) = (b[0], b[1]);
        let (x3, y3) = (c[0], c[1]);

        // Strain-displacement matrix for a constant-strain triangle.
        let bmat = Tri3BMatrix::new(
            y2 - y3,
            0.0,
            y3 - y1,
            0.0,
            y1 - y2,
            0.0,
            0.0,
            x3 - x2,
            0.0,
            x1 - x3,
            0.0,
            x2 - x1,
            x3 - x2,
            y2 - y3,
            x1 - x3,
            y3 - y1,
            x2 - x1,
            y1 - y2,
        ) * inv_two_area;

        let d = material.d_matrix_plane(plane_model);
        let thickness_factor = section.thickness_factor(plane_model);
        Ok(Self {
            area,
            b: bmat,
            d,
            plane_model,
            material: *material,
            thickness_factor,
        })
    }

    pub fn stiffness(&self) -> Tri3KMatrix {
        let db = self.d * self.b;
        self.b.transpose() * db * (self.thickness_factor * self.area)
    }

    pub fn stress(&self, local_displacement: &SVector<f64, 6>) -> SVector<f64, 3> {
        self.d * self.b * local_displacement
    }

    fn full_stress(&self, in_plane: SVector<f64, 3>) -> [f64; 6] {
        let stress = [
            in_plane[0],
            in_plane[1],
            self.material
                .sigma_z(self.plane_model, [in_plane[0], in_plane[1], in_plane[2]]),
            in_plane[2],
            0.0,
            0.0,
        ];
        stress
    }

    /// The constant stress is reported once at the reference centroid.
    pub fn stress_samples(&self, local_displacement: &SVector<f64, 6>) -> Vec<StressValue> {
        let stress = self.full_stress(self.stress(local_displacement));
        vec![StressValue {
            local: [1.0 / 3.0, 1.0 / 3.0, 0.0],
            stress,
        }]
    }
}
