use faer::sparse::Triplet;
use fem_types::model::Model;

use crate::dof::{DofId, DofMap};
use crate::element::ElementKernel;
use crate::error::FemError;
use crate::material::{MaterialExt, SectionExt};
use crate::mesh::ElemId;

pub struct Assembly {
    pub dof_map: DofMap,
    /// Full stiffness matrix entries. The matrix is stored as triplets rather
    /// than a sparse matrix so that constrained rows/columns can be filtered
    /// into a reduced system without mutating the matrix.
    pub triplets: Vec<Triplet<usize, usize, f64>>,
}

pub fn assemble(model: &Model) -> Result<Assembly, FemError> {
    let mesh = &model.mesh;
    mesh.validate()?;

    model
        .validate_sections()
        .map_err(|error| FemError::InvalidMaterial(error.to_string()))?;
    for section in &model.sections {
        section.validate(model.plane_model)?;
    }
    for material in &model.materials {
        material.validate(model.plane_model)?;
    }

    let dof_map = DofMap::new(mesh.nodes.len());
    let mut triplets = Vec::with_capacity(mesh.elements.len() * 144);

    for (element_index, element) in mesh.elements.iter().enumerate() {
        let element_id = ElemId(element_index as u32);
        let (section, material) = model.section_and_material_for(element_id).ok_or_else(|| {
            FemError::InvalidMaterial(format!(
                "element {element_index} has no section or material assignment"
            ))
        })?;
        let kernel = ElementKernel::new(
            element_index,
            *element,
            mesh,
            material,
            section,
            model.plane_model,
        )?;
        let k = kernel.stiffness()?;
        let dofs: Vec<DofId> = element
            .nodes()
            .iter()
            .flat_map(|&node| [dof_map.dof(node, 0), dof_map.dof(node, 1)])
            .collect();
        debug_assert_eq!(dofs.len(), kernel.ndof());
        debug_assert_eq!((k.nrows(), k.ncols()), (dofs.len(), dofs.len()));

        for i in 0..dofs.len() {
            for j in 0..dofs.len() {
                let value = k[(i, j)];
                if value != 0.0 {
                    triplets.push(Triplet::new(dofs[i].index(), dofs[j].index(), value));
                }
            }
        }
    }

    Ok(Assembly { dof_map, triplets })
}
