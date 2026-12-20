use faer::sparse::Triplet;
use fem_types::model::Model;

use crate::dof::DofMap;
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

    if mesh.dimension() != Some(model.analysis.dimension()) {
        return Err(FemError::AnalysisMismatch(format!(
            "the mesh is {}-dimensional but the model analysis is {:?}",
            mesh.dimension().unwrap_or(0),
            model.analysis
        )));
    }

    model
        .validate_sections()
        .map_err(|error| FemError::InvalidMaterial(error.to_string()))?;
    for section in &model.sections {
        section.validate(model.analysis)?;
    }
    for material in &model.materials {
        material.validate(model.analysis)?;
    }

    let dof_map = DofMap::from_analysis(mesh.nodes.len(), model.analysis);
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
            model.analysis,
        )?;
        let k = kernel.stiffness()?;
        let mut dofs = Vec::with_capacity(kernel.ndof());
        for &node in element.nodes() {
            for component in 0..dof_map.dofs_per_node() {
                dofs.push(dof_map.dof(node, component));
            }
        }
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
