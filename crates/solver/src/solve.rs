use faer::linalg::solvers::Solve;
use faer::sparse::{SparseColMat, Triplet};
use fem_types::model::Model;

use crate::assemble::assemble;
use crate::bc::BoundaryConditions;
use crate::element::ElementKernel;
use crate::error::FemError;
use crate::mesh::ElemId;
use crate::result::{ElementStress, SolveResult, StressSample, von_mises_stress};

pub fn solve(model: &Model, bc: &BoundaryConditions) -> Result<SolveResult, FemError> {
    let mesh = &model.mesh;
    let assembly = assemble(model)?;
    let dof_map = &assembly.dof_map;
    let ndof = dof_map.ndof();
    let external_force = bc.force_vector(dof_map);

    for (&dof, &value) in &bc.forces {
        if dof.index() >= ndof {
            return Err(FemError::InvalidInput(
                "boundary condition references a DOF outside the mesh".to_owned(),
            ));
        }
        if !value.is_finite() {
            return Err(FemError::InvalidInput(
                "force contains a non-finite value".to_owned(),
            ));
        }
    }

    if bc.prescribed.is_empty() && bc.links.is_empty() {
        return Err(FemError::InsufficientConstraints { count: 0 });
    }

    // Prescribed displacements are links to a virtual ground DOF, so both
    // fixed and periodic DOFs go through the same reduction path.
    let relations = crate::constraints::resolve(dof_map, &bc.prescribed, &bc.links)?;
    let free_count = relations.free_count();

    let mut reduced_rhs = vec![0.0; free_count];
    for i in 0..ndof {
        if let Some(ri) = relations.reduced_index[i] {
            reduced_rhs[ri] += external_force[i];
        }
    }

    let mut reduced_triplets = Vec::with_capacity(assembly.triplets.len());
    for entry in &assembly.triplets {
        let (i, j, value) = (entry.row, entry.col, entry.val);

        // Only rows that survive the transformation contribute. The constant
        // part of u_j (prescribed value or periodic offset) moves to the RHS.
        let Some(ri) = relations.reduced_index[i] else {
            continue;
        };
        if let Some(rj) = relations.reduced_index[j] {
            reduced_triplets.push(Triplet::new(ri, rj, value));
        }
        reduced_rhs[ri] -= value * relations.constant[j];
    }

    let mut displacement = relations.constant.clone();

    if free_count > 0 {
        let reduced = SparseColMat::<usize, f64>::try_new_from_triplets(
            free_count,
            free_count,
            &reduced_triplets,
        )
        .map_err(|e| FemError::SingularMatrix(format!("{e:?}")))?;

        let lu = reduced.sp_lu().map_err(|e| {
            FemError::SingularMatrix(format!(
                "{e:?}; the model may have unconstrained rigid-body modes or a mechanism"
            ))
        })?;

        let rhs = faer::Mat::<f64>::from_fn(free_count, 1, |i, _| reduced_rhs[i]);
        let solution = lu.solve(rhs);

        for i in 0..ndof {
            if let Some(ri) = relations.reduced_index[i] {
                let value = solution[(ri, 0)];
                if !value.is_finite() {
                    return Err(FemError::SingularMatrix(
                        "solution contains a non-finite value".to_owned(),
                    ));
                }
                displacement[i] = value + relations.constant[i];
            }
        }
    }

    // r = K u - f_ext. This uses the full stiffness matrix, including rows and
    // columns belonging to constrained DOFs.
    let mut reactions = vec![0.0; ndof];
    for entry in &assembly.triplets {
        reactions[entry.row] += entry.val * displacement[entry.col];
    }
    for i in 0..ndof {
        reactions[i] -= external_force[i];
    }

    // Check equilibrium on the independent (reduced) DOFs. A single master row
    // is not balanced by itself: the constraint forces of its slaves are
    // transferred to it, so the reactions of the whole tied set must cancel.
    let mut reduced_reactions = vec![0.0; free_count];
    for i in 0..ndof {
        if let Some(ri) = relations.reduced_index[i] {
            reduced_reactions[ri] += reactions[i];
        }
    }
    let max_residual = reduced_reactions
        .iter()
        .map(|value| value.abs())
        .fold(0.0_f64, f64::max);

    let mut stresses = Vec::with_capacity(mesh.elements.len());
    let mut max_displacement = 0.0_f64;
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
        let mut ue = Vec::with_capacity(kernel.ndof());
        for &node in element.nodes() {
            for component in 0..dof_map.dofs_per_node() {
                ue.push(displacement[dof_map.dof(node, component).index()]);
            }
        }
        let samples = kernel
            .stress_samples(&ue)?
            .into_iter()
            .map(|value| {
                let von_mises = von_mises_stress(value.stress);
                StressSample {
                    local: value.local,
                    stress: value.stress,
                    von_mises,
                }
            })
            .collect();
        stresses.push(ElementStress {
            element: element_id,
            samples,
        });
    }

    for node_index in 0..mesh.nodes.len() {
        let mut squared = 0.0;
        for component in 0..dof_map.dofs_per_node() {
            let value = displacement[node_index * dof_map.dofs_per_node() + component];
            squared += value * value;
        }
        max_displacement = max_displacement.max(squared.sqrt());
    }

    Ok(SolveResult {
        displacements: displacement,
        reactions,
        dofs_per_node: dof_map.dofs_per_node(),
        stresses,
        max_displacement,
        max_residual,
    })
}
