use serde::{Deserialize, Serialize};

use crate::material::{Material, MaterialId};
use crate::mesh::{ElemId, Mesh};
use crate::section::{Section, SectionAssignment, SectionAssignmentError, SectionId};

/// Plane stress vs plane strain is a property of a two-dimensional analysis,
/// not of a single material.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
pub enum PlaneModel {
    PlaneStress,
    PlaneStrain,
}

/// Top-level analysis type. The analysis determines the number of degrees of
/// freedom per node and which element families are valid.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
pub enum Analysis {
    Plane(PlaneModel),
    Solid3D,
}

impl Analysis {
    pub const fn dimension(self) -> usize {
        match self {
            Self::Plane(_) => 2,
            Self::Solid3D => 3,
        }
    }

    pub const fn dofs_per_node(self) -> usize {
        self.dimension()
    }

    pub const fn plane_model(self) -> Option<PlaneModel> {
        match self {
            Self::Plane(plane_model) => Some(plane_model),
            Self::Solid3D => None,
        }
    }

    pub const fn is_3d(self) -> bool {
        matches!(self, Self::Solid3D)
    }
}

impl From<PlaneModel> for Analysis {
    fn from(plane_model: PlaneModel) -> Self {
        Self::Plane(plane_model)
    }
}

/// A complete analysis model: geometry, the global analysis type, the
/// material and section libraries, and the element-to-section assignment.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct Model {
    pub mesh: Mesh,
    pub analysis: Analysis,
    /// Constitutive models.
    pub materials: Vec<Material>,
    /// Regions that reference a material and carry geometric properties such
    /// as the plane-stress thickness.
    pub sections: Vec<Section>,
    pub element_sections: SectionAssignment,
}

impl Model {
    /// One material and one default section (unit thickness) for the whole
    /// mesh.
    pub fn uniform(mesh: Mesh, analysis: impl Into<Analysis>, material: Material) -> Self {
        Self {
            mesh,
            analysis: analysis.into(),
            materials: vec![material],
            sections: vec![Section::default()],
            element_sections: SectionAssignment::Uniform(SectionId(0)),
        }
    }

    /// Set the thickness of the first section, for the common single-section
    /// model. Ignored by 3D analyses.
    pub fn with_thickness(mut self, thickness: f64) -> Self {
        if let Some(section) = self.sections.first_mut() {
            section.thickness = thickness;
        }
        self
    }

    pub fn material(&self, material: MaterialId) -> Option<&Material> {
        self.materials.get(material.index())
    }

    pub fn section(&self, section: SectionId) -> Option<&Section> {
        self.sections.get(section.index())
    }

    pub fn section_for(&self, element: ElemId) -> Option<&Section> {
        self.section(self.element_sections.get(element)?)
    }

    pub fn material_for(&self, element: ElemId) -> Option<&Material> {
        self.material(self.section_for(element)?.material)
    }

    /// Resolve both the section and its material for one element.
    pub fn section_and_material_for(&self, element: ElemId) -> Option<(&Section, &Material)> {
        let section = self.section_for(element)?;
        let material = self.material(section.material)?;
        Some((section, material))
    }

    /// Structural checks that do not depend on the solver: a non-empty section
    /// list, one assignment entry per element, every section id inside the
    /// list and every section pointing at an existing material. Material
    /// parameter validation (E > 0, ...) lives in the solver.
    pub fn validate_sections(&self) -> Result<(), SectionAssignmentError> {
        if self.sections.is_empty() {
            return Err(SectionAssignmentError::EmptySections);
        }
        self.element_sections
            .validate(self.mesh.elements.len(), self.sections.len())?;
        for (index, section) in self.sections.iter().enumerate() {
            if section.material.index() >= self.materials.len() {
                return Err(SectionAssignmentError::UnknownMaterial {
                    section: index,
                    material: section.material,
                });
            }
        }
        Ok(())
    }
}
