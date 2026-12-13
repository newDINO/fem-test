use serde::{Deserialize, Serialize};

use crate::material::MaterialId;
use crate::mesh::ElemId;

/// Stable index into the section list of a [`crate::Model`].
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, PartialOrd, Ord, Serialize, Deserialize)]
pub struct SectionId(pub u32);

impl SectionId {
    pub const fn index(self) -> usize {
        self.0 as usize
    }
}

/// Geometric properties of a region, kept separate from the constitutive
/// material. As in an Abaqus section, the thickness scales the plane-stress
/// stiffness; plane strain uses unit thickness and ignores it.
#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
pub struct Section {
    pub material: MaterialId,
    /// Only used for plane stress. Plane strain uses unit thickness.
    pub thickness: f64,
}

impl Default for Section {
    fn default() -> Self {
        Self {
            material: MaterialId(0),
            thickness: 1.0,
        }
    }
}

/// How elements map to sections. Both variants describe the same kind of data;
/// `Uniform` is the compact form for the common case.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum SectionAssignment {
    Uniform(SectionId),
    /// One entry per triangle. The length must match the mesh.
    PerElement(Vec<SectionId>),
}

impl SectionAssignment {
    pub fn uniform(section: SectionId) -> Self {
        Self::Uniform(section)
    }

    pub fn get(&self, element: ElemId) -> Option<SectionId> {
        match self {
            Self::Uniform(section) => Some(*section),
            Self::PerElement(sections) => sections.get(element.index()).copied(),
        }
    }

    pub fn is_uniform(&self) -> bool {
        matches!(self, Self::Uniform(_))
    }

    pub fn entry_count(&self) -> usize {
        match self {
            Self::Uniform(_) => 1,
            Self::PerElement(sections) => sections.len(),
        }
    }

    /// Check that every entry points into a section list with `section_count`
    /// entries. `PerElement` assignments must also cover every element.
    pub fn validate(
        &self,
        element_count: usize,
        section_count: usize,
    ) -> Result<(), SectionAssignmentError> {
        match self {
            Self::Uniform(section) => check_section(*section, None, section_count),
            Self::PerElement(sections) => {
                if sections.len() != element_count {
                    return Err(SectionAssignmentError::Length {
                        expected: element_count,
                        found: sections.len(),
                    });
                }
                for (element, section) in sections.iter().enumerate() {
                    check_section(*section, Some(element), section_count)?;
                }
                Ok(())
            }
        }
    }

    /// Replace the whole assignment with a single section.
    pub fn set_all(&mut self, section: SectionId) {
        *self = Self::Uniform(section);
    }

    /// Assign one element without losing the other entries. Expands a uniform
    /// assignment to per-element data only when the new section differs.
    pub fn set(&mut self, element: ElemId, section: SectionId, element_count: usize) {
        match self {
            Self::Uniform(current) => {
                if *current == section {
                    return;
                }
                let mut sections = vec![*current; element_count];
                if let Some(slot) = sections.get_mut(element.index()) {
                    *slot = section;
                }
                *self = Self::PerElement(sections);
            }
            Self::PerElement(sections) => {
                if let Some(slot) = sections.get_mut(element.index()) {
                    *slot = section;
                }
            }
        }
    }

    /// Collapse a per-element assignment back to `Uniform` when every entry
    /// agrees.
    pub fn compact(&mut self) {
        let Self::PerElement(sections) = self else {
            return;
        };
        if let Some(first) = sections.first().copied()
            && sections.iter().all(|section| *section == first)
        {
            *self = Self::Uniform(first);
        }
    }
}

fn check_section(
    section: SectionId,
    element: Option<usize>,
    section_count: usize,
) -> Result<(), SectionAssignmentError> {
    if section.index() >= section_count {
        Err(SectionAssignmentError::UnknownSection { element, section })
    } else {
        Ok(())
    }
}

#[derive(Clone, Debug, PartialEq, Eq)]
pub enum SectionAssignmentError {
    EmptySections,
    Length {
        expected: usize,
        found: usize,
    },
    UnknownSection {
        element: Option<usize>,
        section: SectionId,
    },
    UnknownMaterial {
        section: usize,
        material: MaterialId,
    },
}

impl std::fmt::Display for SectionAssignmentError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            Self::EmptySections => write!(f, "the section list is empty"),
            Self::Length { expected, found } => write!(
                f,
                "section assignment has {found} entries but the mesh has {expected} elements"
            ),
            Self::UnknownSection {
                element: Some(element),
                section,
            } => write!(
                f,
                "element {element} references unknown section {}",
                section.0
            ),
            Self::UnknownSection {
                element: None,
                section,
            } => write!(f, "assignment references unknown section {}", section.0),
            Self::UnknownMaterial { section, material } => write!(
                f,
                "section {section} references unknown material {}",
                material.0
            ),
        }
    }
}

impl std::error::Error for SectionAssignmentError {}
