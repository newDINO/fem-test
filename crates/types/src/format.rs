//! MessagePack container for meshes, models and results.
//!
//! The whole file is a single MessagePack map written by `rmp-serde` with named
//! fields, so a generic MessagePack viewer can open it. `version` is an ordinary
//! field rather than a binary header:
//!
//! ```text
//! { "version": 6, "mesh": { ... }, ... }
//! ```
//!
//! A reader checks `version` after decoding; a file with an incompatible
//! version is rejected instead of being reinterpreted. Unknown fields are
//! ignored, so adding an optional field does not need a version bump.
//!
//! The format is still under active development and only stable formats will
//! get migration code.

use std::io::{Read, Write};
#[cfg(not(target_family = "wasm"))]
use std::path::Path;

use serde::{Deserialize, Serialize};

use crate::model::{Analysis, Model};
use crate::result::von_mises_stress;
use crate::section::{Section, SectionAssignment};
use crate::{
    ElemId, ElementStress, Material, Mesh, NodeId, SolveResult, StressSample, StressValue,
};

pub const VERSION: u16 = 6;

/// A file. The mesh is always present; the analysis fields form one unit:
/// either all of `analysis`, `materials`, `sections` and
/// `element_sections` are present (a complete model), or none of them are (a
/// mesh-only file).
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct File {
    /// File format version, checked by [`read_bytes`]. Constructors always use
    /// [`VERSION`]; it is a payload field so that the file stays plain
    /// MessagePack.
    pub version: u16,
    pub mesh: Mesh,
    #[serde(default)]
    pub analysis: Option<Analysis>,
    #[serde(default)]
    pub materials: Vec<Material>,
    #[serde(default)]
    pub sections: Vec<Section>,
    #[serde(default)]
    pub element_sections: Option<SectionAssignment>,
    #[serde(default)]
    pub boundary: Option<Boundary>,
    #[serde(default)]
    pub results: Option<Results>,
}

impl File {
    /// A mesh-only file, for mesh generators that do not know about materials.
    pub fn new(mesh: Mesh) -> Self {
        Self {
            version: VERSION,
            mesh,
            analysis: None,
            materials: Vec::new(),
            sections: Vec::new(),
            element_sections: None,
            boundary: None,
            results: None,
        }
    }

    pub fn from_model(model: Model) -> Self {
        let Model {
            mesh,
            analysis,
            materials,
            sections,
            element_sections,
        } = model;
        Self {
            version: VERSION,
            mesh,
            analysis: Some(analysis),
            materials,
            sections,
            element_sections: Some(element_sections),
            boundary: None,
            results: None,
        }
    }

    pub fn with_boundary(mut self, boundary: Boundary) -> Self {
        self.boundary = Some(boundary);
        self
    }

    pub fn with_results(mut self, results: Results) -> Self {
        self.results = Some(results);
        self
    }

    /// Build the complete analysis model. Returns `Ok(None)` for a mesh-only
    /// file; a partially specified analysis section is an error.
    pub fn model(&self) -> Result<Option<Model>, FormatError> {
        let has_analysis = self.analysis.is_some()
            || !self.materials.is_empty()
            || !self.sections.is_empty()
            || self.element_sections.is_some();
        if !has_analysis {
            return Ok(None);
        }

        let Some(analysis) = self.analysis else {
            return Err(FormatError::InvalidModel(
                "analysis type is missing (materials are present)".to_owned(),
            ));
        };
        if self.materials.is_empty() {
            return Err(FormatError::InvalidModel(
                "material library is empty (analysis type is present)".to_owned(),
            ));
        }
        if self.sections.is_empty() {
            return Err(FormatError::InvalidModel(
                "section list is empty (materials are present)".to_owned(),
            ));
        }
        let Some(element_sections) = &self.element_sections else {
            return Err(FormatError::InvalidModel(
                "element section assignment is missing".to_owned(),
            ));
        };

        let model = Model {
            mesh: self.mesh.clone(),
            analysis,
            materials: self.materials.clone(),
            sections: self.sections.clone(),
            element_sections: element_sections.clone(),
        };
        model
            .validate_sections()
            .map_err(|error| FormatError::InvalidModel(error.to_string()))?;
        Ok(Some(model))
    }
}

/// Boundary conditions stored in node terms, not in solver DOF indices.
///
/// `component` is `0 = Ux`, `1 = Uy`, `2 = Uz`. When loading a model the
/// solver checks the component against the analysis' DOFs per node, so a 2D
/// model rejects `Uz` while a 3D model accepts it without changing the format.
#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
pub struct DofValue {
    pub node: NodeId,
    pub component: u8,
    pub value: f64,
}

/// One scalar degree of freedom, addressed by node and component.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
pub struct DofRef {
    pub node: NodeId,
    pub component: u8,
}

/// A linear multi-point constraint `u_slave = u_master + offset`.
///
/// Periodic boundary conditions are a special case: for small strains the
/// offset between a node and its image under a lattice vector `a` is
/// `offset = macro_strain * a`. The offset is stored explicitly so that the
/// file describes one complete load case; a generator can recompute it for a
/// different macro strain.
#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
pub struct DofLink {
    pub slave: DofRef,
    pub master: DofRef,
    pub offset: f64,
}

#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
pub struct Boundary {
    #[serde(default)]
    pub prescribed: Vec<DofValue>,
    #[serde(default)]
    pub forces: Vec<DofValue>,
    /// Multi-point constraints, for example periodic boundary conditions.
    #[serde(default)]
    pub links: Vec<DofLink>,
}

/// Node-major and element-major arrays. Derived values such as von Mises
/// stress, plane-strain `sigma_z` and the maximum displacement are recomputed
/// on load.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct Results {
    /// `displacements[i] = [ux, uy, uz]` for node `i`; the z component is
    /// zero for two-dimensional analyses.
    pub displacements: Vec<[f64; 3]>,
    /// `reactions[i] = [rx, ry, rz]` for node `i`, when stored.
    #[serde(default)]
    pub reactions: Option<Vec<[f64; 3]>>,
    /// Per-element stress samples. Each element entry stores one or more
    /// samples in its reference element; constant-strain elements have one
    /// sample, while Quad4/Quad8/Tet10/Hex8/Hex20 store one sample per local
    /// node.
    pub stresses: Vec<Vec<StressValue>>,
    /// Diagnostic only; cannot be derived from the displacement field.
    #[serde(default)]
    pub max_residual: Option<f64>,
}

impl Results {
    pub fn from_solve(result: &SolveResult) -> Self {
        fn node_values(values: &[f64], dofs_per_node: usize) -> Vec<[f64; 3]> {
            values
                .chunks_exact(dofs_per_node)
                .map(|chunk| {
                    [
                        chunk[0],
                        chunk.get(1).copied().unwrap_or(0.0),
                        chunk.get(2).copied().unwrap_or(0.0),
                    ]
                })
                .collect()
        }

        let displacements = node_values(&result.displacements, result.dofs_per_node);
        let reactions = node_values(&result.reactions, result.dofs_per_node);
        let stresses = result
            .stresses
            .iter()
            .map(|element| {
                element
                    .samples
                    .iter()
                    .map(|sample| StressValue {
                        local: sample.local,
                        stress: sample.stress,
                    })
                    .collect()
            })
            .collect();

        Self {
            displacements,
            reactions: Some(reactions),
            stresses,
            max_residual: Some(result.max_residual),
        }
    }

    pub fn to_solve(&self, model: &Model) -> Result<SolveResult, FormatError> {
        let mesh = &model.mesh;
        let dofs_per_node = model.analysis.dofs_per_node();

        if self.displacements.len() != mesh.nodes.len() {
            return Err(FormatError::InvalidResult(format!(
                "results contain {} nodes but the mesh has {}",
                self.displacements.len(),
                mesh.nodes.len()
            )));
        }
        if self.stresses.len() != mesh.elements.len() {
            return Err(FormatError::InvalidResult(format!(
                "results contain {} elements but the mesh has {}",
                self.stresses.len(),
                mesh.elements.len()
            )));
        }
        model
            .validate_sections()
            .map_err(|error| FormatError::InvalidModel(error.to_string()))?;

        let displacements = self
            .displacements
            .iter()
            .flat_map(|value| value[..dofs_per_node].iter().copied())
            .collect();
        let reactions = match &self.reactions {
            Some(values) => {
                if values.len() != mesh.nodes.len() {
                    return Err(FormatError::InvalidResult(format!(
                        "results contain {} reaction nodes but the mesh has {}",
                        values.len(),
                        mesh.nodes.len()
                    )));
                }
                values
                    .iter()
                    .flat_map(|value| value[..dofs_per_node].iter().copied())
                    .collect()
            }
            None => vec![0.0; mesh.nodes.len() * dofs_per_node],
        };

        let mut stresses = Vec::with_capacity(self.stresses.len());
        for (index, samples) in self.stresses.iter().enumerate() {
            let element = ElemId(index as u32);
            let material = model.material_for(element).ok_or_else(|| {
                FormatError::InvalidModel(format!("element {index} has no material"))
            })?;
            if samples.is_empty() {
                return Err(FormatError::InvalidResult(format!(
                    "element {index} has no stress samples"
                )));
            }
            let mut resolved = Vec::with_capacity(samples.len());
            for sample in samples {
                if !sample
                    .local
                    .iter()
                    .chain(sample.stress.iter())
                    .all(|v| v.is_finite())
                {
                    return Err(FormatError::InvalidResult(format!(
                        "element {index} contains a non-finite stress sample"
                    )));
                }
                let mut stress = sample.stress;
                if let Some(plane_model) = model.analysis.plane_model() {
                    // Plane strain sigma_z is derived rather than independent
                    // input, so recompute it when loading a file.
                    stress[2] = material.sigma_z(plane_model, [stress[0], stress[1], stress[3]]);
                }
                let von_mises = von_mises_stress(stress);
                resolved.push(StressSample {
                    local: sample.local,
                    stress,
                    von_mises,
                });
            }
            stresses.push(ElementStress {
                element,
                samples: resolved,
            });
        }

        let max_displacement = self
            .displacements
            .iter()
            .map(|d| {
                d[..dofs_per_node]
                    .iter()
                    .map(|value| value * value)
                    .sum::<f64>()
                    .sqrt()
            })
            .fold(0.0, f64::max);

        Ok(SolveResult {
            displacements,
            reactions,
            dofs_per_node,
            stresses,
            max_displacement,
            max_residual: self.max_residual.unwrap_or(0.0),
        })
    }
}

#[derive(Debug, thiserror::Error)]
pub enum FormatError {
    #[error("I/O error: {0}")]
    Io(#[from] std::io::Error),
    #[error("unsupported FEM file version {found} (this build reads version {expected})")]
    UnsupportedVersion { found: u16, expected: u16 },
    #[error("MessagePack decode failed: {0}")]
    Decode(#[from] rmp_serde::decode::Error),
    #[error("MessagePack encode failed: {0}")]
    Encode(#[from] rmp_serde::encode::Error),
    #[error("trailing bytes after the payload")]
    TrailingBytes,
    #[error("invalid analysis model in file: {0}")]
    InvalidModel(String),
    #[error("invalid result file: {0}")]
    InvalidResult(String),
}

/// Serialize to a new byte vector.
pub fn to_bytes(file: &File) -> Result<Vec<u8>, FormatError> {
    Ok(rmp_serde::to_vec_named(file)?)
}

/// Serialize to any writer.
pub fn write<W: Write>(mut writer: W, file: &File) -> Result<(), FormatError> {
    writer.write_all(&to_bytes(file)?)?;
    Ok(())
}

/// Deserialize from any reader. The whole file is buffered so that trailing
/// bytes can be detected; mesh files are small enough that this is fine.
pub fn read<R: Read>(mut reader: R) -> Result<File, FormatError> {
    let mut bytes = Vec::new();
    reader.read_to_end(&mut bytes)?;
    read_bytes(&bytes)
}

pub fn read_bytes(bytes: &[u8]) -> Result<File, FormatError> {
    let mut deserializer = rmp_serde::Deserializer::new(std::io::Cursor::new(bytes));
    let file = File::deserialize(&mut deserializer)?;

    if file.version != VERSION {
        return Err(FormatError::UnsupportedVersion {
            found: file.version,
            expected: VERSION,
        });
    }

    if deserializer.position() as usize != bytes.len() {
        return Err(FormatError::TrailingBytes);
    }

    Ok(file)
}

#[cfg(not(target_family = "wasm"))]
pub fn read_from_path(path: impl AsRef<Path>) -> Result<File, FormatError> {
    read(std::fs::File::open(path)?)
}

/// Write pre-serialized bytes through a temporary file so that a crash cannot
/// leave a half-written project behind.
#[cfg(not(target_family = "wasm"))]
pub fn write_bytes_to_path(path: impl AsRef<Path>, bytes: &[u8]) -> Result<(), FormatError> {
    let path = path.as_ref();
    let temporary = path.with_extension("fem.tmp");

    {
        let mut handle = std::fs::File::create(&temporary)?;
        handle.write_all(bytes)?;
        handle.flush()?;
    }

    std::fs::rename(&temporary, path)?;
    Ok(())
}

/// Write through a temporary file so that a crash cannot leave a half-written
/// project behind.
#[cfg(not(target_family = "wasm"))]
pub fn write_to_path(path: impl AsRef<Path>, file: &File) -> Result<(), FormatError> {
    write_bytes_to_path(path, &to_bytes(file)?)
}
