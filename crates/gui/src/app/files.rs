use eframe::egui;
use fem_import::{
    ImportError, SolidImportOptions, SolidImportReport, StlImportMode, StlImportOptions,
    TetrahedralizationOptions, load_stl_bytes, load_stl_solid_bytes_with_tetra_options,
};
use fem_solver::{
    Analysis, BoundaryConditions, DofMap, Material, Model, NodeId, PlaneModel, Section,
    SectionAssignment, SectionId,
};
use fem_types::format::{self, File as ProjectFile, Results};

use crate::platform::{self, FileRef, TaskOutcome};

use super::FemApp;
use super::stl_import::StlImportState;

impl FemApp {
    pub(super) fn start_file_task(&mut self, task: platform::FileTask) {
        self.file_task = Some(task);
        self.poll_file_task();
    }

    pub(super) fn poll_file_task(&mut self) {
        let Some(outcome) = self.file_task.as_mut().and_then(|task| task.poll()) else {
            return;
        };
        self.file_task = None;

        match outcome {
            TaskOutcome::Opened { file, bytes } => self.open_file(file, &bytes),
            TaskOutcome::Saved { file } => {
                self.project = Some(file.clone());
                self.error = None;
                self.status = format!("已保存到 {}", file.display());
            }
            TaskOutcome::Cancelled => {
                self.status = "已取消文件操作".to_owned();
            }
            TaskOutcome::Failed(message) => {
                self.error = Some(message);
                self.status = "文件操作失败".to_owned();
            }
        }
    }

    pub(super) fn open_dialog(&mut self, ctx: &egui::Context) {
        if self.file_task.is_some() {
            self.status = "请等待当前文件任务完成".to_owned();
            return;
        }
        self.error = None;
        self.status = "正在打开文件…".to_owned();
        let task = platform::open(ctx);
        self.start_file_task(task);
    }

    pub(super) fn save(&mut self, ctx: &egui::Context, save_as: bool) {
        if self.mesh.is_none() {
            self.error = Some("没有可保存的网格".to_owned());
            return;
        }
        if self.file_task.is_some() {
            self.status = "请等待当前文件任务完成".to_owned();
            return;
        }

        let Some(model) = self.build_model() else {
            self.error = Some("没有可保存的网格".to_owned());
            return;
        };
        let dofs = DofMap::from_analysis(model.mesh.nodes.len(), model.analysis);
        let mut file = ProjectFile::from_model(model).with_boundary(self.bc.to_file(&dofs));
        if let Some(result) = &self.result {
            file = file.with_results(Results::from_solve(result));
        }

        let bytes = match format::to_bytes(&file) {
            Ok(bytes) => bytes,
            Err(error) => {
                self.error = Some(error.to_string());
                self.status = "保存失败".to_owned();
                return;
            }
        };

        self.error = None;
        self.status = "正在保存…".to_owned();
        let task = platform::save(
            ctx,
            self.project.as_ref(),
            save_as,
            self.suggested_file_name(),
            bytes,
        );
        self.start_file_task(task);
    }

    pub(super) fn suggested_file_name(&self) -> String {
        if let Some(project) = &self.project {
            return project.name().to_owned();
        }
        if let Some(source) = &self.stl_source {
            let name = source.name();
            let stem = name.rsplit_once('.').map_or(name, |(stem, _)| stem);
            return format!("{stem}.fem");
        }
        "project.fem".to_owned()
    }

    pub(super) fn open_file(&mut self, file: FileRef, bytes: &[u8]) {
        self.stl_dialog = None;
        self.show_example_dialog = false;
        let extension = std::path::Path::new(file.name())
            .extension()
            .and_then(|value| value.to_str())
            .map(|value| value.to_ascii_lowercase());

        match extension.as_deref() {
            Some("fem") => self.load_fem(file, bytes),
            Some("stl") => self.begin_stl_import(file),
            _ => {
                self.error = Some(format!(
                    "无法识别 {}：请选择 .fem 项目或 .stl 网格",
                    file.display()
                ));
                self.status = "未加载文件".to_owned();
            }
        }
    }

    pub(super) fn load_3d_example(&mut self) {
        self.show_example_dialog = false;
        const NX: usize = 6;
        const NY: usize = 2;
        const NZ: usize = 2;
        const LENGTH: f64 = 6.0;
        const WIDTH: f64 = 2.0;
        const HEIGHT: f64 = 1.0;

        let mesh = fem_meshgen::structured_box_tet4(NX, NY, NZ, [LENGTH, WIDTH, HEIGHT]);
        let node_count = mesh.nodes.len();
        let element_count = mesh.elements.len();
        let analysis = Analysis::Solid3D;
        let dofs = DofMap::from_analysis(node_count, analysis);

        // Simple cantilever load case: fixed left face, distributed -Y load on
        // the right face. The user can still edit it freely afterwards.
        let mut bc = BoundaryConditions::default();
        let right_nodes: Vec<NodeId> = mesh
            .nodes
            .iter()
            .enumerate()
            .filter(|(_, node)| (node.position[0] - LENGTH).abs() < 1e-12)
            .map(|(index, _)| NodeId(index as u32))
            .collect();
        for (index, node) in mesh.nodes.iter().enumerate() {
            let id = NodeId(index as u32);
            if node.position[0].abs() < 1e-12 {
                for component in 0..3 {
                    bc.set_prescribed(dofs.dof(id, component), 0.0);
                }
            }
        }
        if !right_nodes.is_empty() {
            let force = -10.0 / right_nodes.len() as f64;
            for node in right_nodes {
                bc.set_force(dofs.dof(node, 1), force);
            }
        }

        self.mesh = Some(mesh);
        self.analysis = analysis;
        self.materials = vec![Material::default()];
        self.material_index = 0;
        self.sections = vec![Section::default()];
        self.section_index = 0;
        self.element_sections = SectionAssignment::Uniform(SectionId(0));
        self.bc = bc;
        self.result = None;
        self.report = None;
        self.solid_report = None;
        self.selection.clear();
        self.needs_fit = true;
        self.stl_source = None;
        self.project = None;
        self.stl_dialog = None;
        self.error = None;
        self.camera.set_orbital_default();
        self.status = format!(
            "已加载程序生成的 3D 四面体示例：{node_count} 个节点、{element_count} 个 Tet4 单元；已预置左端固定、右端 -Y 载荷，可直接求解"
        );
        self.sync_editor_from_selection();
        self.mark_dirty();
    }

    pub(super) fn load_3d_hex_example(&mut self) {
        self.show_example_dialog = false;
        const NX: usize = 6;
        const NY: usize = 2;
        const NZ: usize = 2;
        const LENGTH: f64 = 6.0;
        const WIDTH: f64 = 2.0;
        const HEIGHT: f64 = 1.0;

        let mesh = fem_meshgen::structured_box_hex8(NX, NY, NZ, [LENGTH, WIDTH, HEIGHT]);
        let node_count = mesh.nodes.len();
        let element_count = mesh.elements.len();
        let analysis = Analysis::Solid3D;
        let dofs = DofMap::from_analysis(node_count, analysis);

        let mut bc = BoundaryConditions::default();
        let right_nodes: Vec<NodeId> = mesh
            .nodes
            .iter()
            .enumerate()
            .filter(|(_, node)| (node.position[0] - LENGTH).abs() < 1e-12)
            .map(|(index, _)| NodeId(index as u32))
            .collect();
        for (index, node) in mesh.nodes.iter().enumerate() {
            let id = NodeId(index as u32);
            if node.position[0].abs() < 1e-12 {
                for component in 0..3 {
                    bc.set_prescribed(dofs.dof(id, component), 0.0);
                }
            }
        }
        if !right_nodes.is_empty() {
            let force = -10.0 / right_nodes.len() as f64;
            for node in right_nodes {
                bc.set_force(dofs.dof(node, 1), force);
            }
        }

        self.mesh = Some(mesh);
        self.analysis = analysis;
        self.materials = vec![Material::default()];
        self.material_index = 0;
        self.sections = vec![Section::default()];
        self.section_index = 0;
        self.element_sections = SectionAssignment::Uniform(SectionId(0));
        self.bc = bc;
        self.result = None;
        self.report = None;
        self.solid_report = None;
        self.selection.clear();
        self.needs_fit = true;
        self.stl_source = None;
        self.project = None;
        self.stl_dialog = None;
        self.error = None;
        self.camera.set_orbital_default();
        self.status = format!(
            "已加载程序生成的 3D 六面体示例：{node_count} 个节点、{element_count} 个 Hex8 单元；已预置左端固定、右端 -Y 载荷，可直接求解"
        );
        self.sync_editor_from_selection();
        self.mark_dirty();
    }

    pub(super) fn load_2d_quad_example(&mut self) {
        self.show_example_dialog = false;
        const NX: usize = 8;
        const NY: usize = 2;
        const LENGTH: f64 = 10.0;
        const HEIGHT: f64 = 2.0;

        let mesh = fem_meshgen::structured_rect_quad4(NX, NY, LENGTH, HEIGHT);
        let node_count = mesh.nodes.len();
        let element_count = mesh.elements.len();
        let analysis = Analysis::Plane(PlaneModel::PlaneStress);
        let dofs = DofMap::from_analysis(node_count, analysis);

        let mut bc = BoundaryConditions::default();
        let right_nodes: Vec<NodeId> = mesh
            .nodes
            .iter()
            .enumerate()
            .filter(|(_, node)| (node.position[0] - LENGTH).abs() < 1e-12)
            .map(|(index, _)| NodeId(index as u32))
            .collect();
        for (index, node) in mesh.nodes.iter().enumerate() {
            let id = NodeId(index as u32);
            if node.position[0].abs() < 1e-12 {
                bc.set_prescribed(dofs.dof(id, 0), 0.0);
                bc.set_prescribed(dofs.dof(id, 1), 0.0);
            }
        }
        if !right_nodes.is_empty() {
            let force = -10.0 / right_nodes.len() as f64;
            for node in right_nodes {
                bc.set_force(dofs.dof(node, 1), force);
            }
        }

        self.mesh = Some(mesh);
        self.analysis = analysis;
        self.materials = vec![Material::default()];
        self.material_index = 0;
        self.sections = vec![Section::default()];
        self.section_index = 0;
        self.element_sections = SectionAssignment::Uniform(SectionId(0));
        self.bc = bc;
        self.result = None;
        self.report = None;
        self.solid_report = None;
        self.selection.clear();
        self.needs_fit = true;
        self.stl_source = None;
        self.project = None;
        self.stl_dialog = None;
        self.error = None;
        self.camera.set_planar();
        self.status = format!(
            "已加载程序生成的 2D 四边形示例：{node_count} 个节点、{element_count} 个 Quad4 单元；已预置左端固定、右端 -Y 载荷，可直接求解"
        );
        self.sync_editor_from_selection();
        self.mark_dirty();
    }

    pub(super) fn load_2d_example(&mut self) {
        self.show_example_dialog = false;
        const SAMPLE_STL: &[u8] = include_bytes!("../../../../assets/plate.stl");
        let source = FileRef::embedded("plate.stl", SAMPLE_STL);
        self.stl_dialog = None;
        self.load_stl_source_with_mode(source, SAMPLE_STL, StlImportMode::Plane2D);
    }

    pub(super) fn begin_stl_import(&mut self, source: FileRef) {
        self.show_example_dialog = false;
        self.error = None;
        self.status = "请选择 STL 导入方式，然后点击“导入”".to_owned();
        self.stl_dialog = Some(StlImportState {
            source,
            imported_mode: None,
        });
    }

    fn load_stl_source_with_mode(
        &mut self,
        source: FileRef,
        bytes: &[u8],
        mode: StlImportMode,
    ) -> bool {
        self.stl_mode = mode;
        match mode {
            StlImportMode::Plane2D => {
                let options = StlImportOptions {
                    drop_axis: self.drop_axis,
                    weld_tolerance: None,
                };
                match load_stl_bytes(bytes, options) {
                    Ok((mesh, report)) => {
                        self.apply_plane_stl(source, mesh, report);
                        true
                    }
                    Err(error) => {
                        self.fail_stl_import(error);
                        false
                    }
                }
            }
            StlImportMode::Solid3D => {
                let tetra_options = TetrahedralizationOptions {
                    interior_resolution: self.solid_interior_resolution,
                    min_quality: self.solid_min_quality,
                };
                match load_stl_solid_bytes_with_tetra_options(
                    bytes,
                    SolidImportOptions::default(),
                    &tetra_options,
                ) {
                    Ok((mesh, report)) => {
                        self.apply_solid_stl(source, mesh, report);
                        true
                    }
                    Err(error) => {
                        self.fail_stl_import(error);
                        false
                    }
                }
            }
        }
    }

    fn apply_plane_stl(
        &mut self,
        source: FileRef,
        mesh: fem_solver::Mesh,
        report: fem_import::ImportReport,
    ) {
        let node_count = mesh.nodes.len();
        let element_count = mesh.elements.len();
        let display = source.display();
        self.stl_mode = StlImportMode::Plane2D;
        self.mesh = Some(mesh);
        self.analysis = Analysis::Plane(PlaneModel::PlaneStress);
        self.report = Some(report);
        self.solid_report = None;
        self.ensure_material_library();
        self.sections = vec![Section::default()];
        self.section_index = 0;
        self.element_sections = SectionAssignment::Uniform(SectionId(0));
        self.bc = BoundaryConditions::default();
        self.result = None;
        self.selection.clear();
        self.needs_fit = true;
        self.camera.set_planar();
        self.stl_source = Some(source);
        self.project = None;
        self.error = None;
        self.status = format!("已从 {display} 加载 {node_count} 个节点、{element_count} 个三角形");
        self.sync_editor_from_selection();
        self.mark_dirty();
    }

    fn apply_solid_stl(
        &mut self,
        source: FileRef,
        mesh: fem_solver::Mesh,
        report: SolidImportReport,
    ) {
        let node_count = mesh.nodes.len();
        let element_count = mesh.elements.len();
        let conforming = report.surface_conforming;
        let display = source.display();
        self.stl_mode = StlImportMode::Solid3D;
        self.mesh = Some(mesh);
        self.analysis = Analysis::Solid3D;
        self.report = None;
        self.solid_report = Some(report);
        self.ensure_material_library();
        self.sections = vec![Section::default()];
        self.section_index = 0;
        self.element_sections = SectionAssignment::Uniform(SectionId(0));
        self.bc = BoundaryConditions::default();
        self.result = None;
        self.selection.clear();
        self.needs_fit = true;
        self.camera.set_orbital_default();
        self.stl_source = Some(source);
        self.project = None;
        self.error = None;
        self.status = if conforming {
            format!("已从 {display} 四面体化：{node_count} 个节点、{element_count} 个 Tet4 单元")
        } else {
            format!(
                "已从 {display} 四面体化：{node_count} 个节点、{element_count} 个 Tet4 单元（近似边界）"
            )
        };
        self.sync_editor_from_selection();
        self.mark_dirty();
    }

    fn fail_stl_import(&mut self, error: ImportError) {
        self.error = Some(error.to_string());
        self.status = "STL 导入失败".to_owned();
    }

    pub(super) fn import_stl(&mut self) {
        let Some((source, reimport)) = self
            .stl_dialog
            .as_ref()
            .map(|state| (state.source.clone(), state.imported_mode.is_some()))
        else {
            return;
        };
        // Re-importing rebuilds the mesh, but the user may have already
        // saved this model as a project; keep Ctrl+S pointing at that file.
        let project = self.project.clone();
        let mode = self.stl_mode;
        let bytes = match source.read() {
            Ok(bytes) => bytes,
            Err(error) => {
                self.error = Some(error);
                self.status = "STL 读取失败".to_owned();
                return;
            }
        };
        self.error = None;
        if self.load_stl_source_with_mode(source, &bytes, mode) {
            if let Some(state) = &mut self.stl_dialog {
                state.imported_mode = Some(mode);
            }
            if reimport {
                self.project = project;
            }
        }
    }

    pub(super) fn load_fem(&mut self, source: FileRef, bytes: &[u8]) {
        let display = source.display();
        let file = match format::read_bytes(bytes) {
            Ok(file) => file,
            Err(error) => {
                self.error = Some(error.to_string());
                self.status = "项目文件读取失败".to_owned();
                return;
            }
        };

        let node_count = file.mesh.nodes.len();
        let element_count = file.mesh.elements.len();

        let model = match file.model() {
            Ok(Some(model)) => model,
            Ok(None) => {
                let analysis = if file.mesh.dimension() == Some(3) {
                    Analysis::Solid3D
                } else {
                    Analysis::Plane(PlaneModel::PlaneStress)
                };
                Model::uniform(file.mesh.clone(), analysis, Material::default())
            }
            Err(error) => {
                self.error = Some(error.to_string());
                self.status = "项目文件中的材料设置无效".to_owned();
                return;
            }
        };

        // A `.fem` file can come from an external generator, so validate the
        // topology before handing it to the renderer (which indexes nodes
        // directly).
        if let Err(error) = model.mesh.validate() {
            self.error = Some(error.to_string());
            self.status = "项目文件中的网格无效".to_owned();
            return;
        }

        let bc = match &file.boundary {
            Some(boundary) => {
                match BoundaryConditions::from_file(boundary, node_count, model.analysis) {
                    Ok(bc) => bc,
                    Err(error) => {
                        self.error = Some(error.to_string());
                        self.status = "项目文件中的边界条件无效".to_owned();
                        return;
                    }
                }
            }
            None => BoundaryConditions::default(),
        };

        let result = match &file.results {
            Some(results) => match results.to_solve(&model) {
                Ok(result) => Some(result),
                Err(error) => {
                    self.error = Some(error.to_string());
                    self.status = "项目文件中的结果无效".to_owned();
                    return;
                }
            },
            None => None,
        };

        let deformation_scale = result
            .as_ref()
            .map(|result| Self::deformation_scale_for(&model.mesh, result));

        let Model {
            mesh,
            analysis,
            materials,
            sections,
            element_sections,
        } = model;
        self.mesh = Some(mesh);
        self.analysis = analysis;
        self.materials = materials;
        self.material_index = 0;
        self.sections = sections;
        self.section_index = 0;
        self.element_sections = element_sections;
        self.bc = bc;
        self.result = result;
        self.report = None;
        self.solid_report = None;
        self.selection.clear();
        self.needs_fit = true;
        if analysis.is_3d() {
            self.camera.set_orbital_default();
        } else {
            self.camera.set_planar();
        }
        self.stl_source = None;
        self.project = Some(source);
        self.stl_dialog = None;
        if let Some(scale) = deformation_scale {
            self.deformation_scale = scale;
        }

        self.error = None;
        self.status = match &self.result {
            Some(_) => {
                format!("已打开 {display}：{node_count} 个节点、{element_count} 个单元（含结果）")
            }
            None => format!("已打开 {display}：{node_count} 个节点、{element_count} 个单元"),
        };
        self.sync_editor_from_selection();
        self.mark_dirty();
    }

    pub(super) fn build_model(&self) -> Option<Model> {
        self.mesh.clone().map(|mesh| Model {
            mesh,
            analysis: self.analysis,
            materials: self.materials.clone(),
            sections: self.sections.clone(),
            element_sections: self.element_sections.clone(),
        })
    }

    pub(super) fn ensure_material_library(&mut self) {
        if self.materials.is_empty() {
            self.materials.push(Material::default());
        }
        self.material_index = self.material_index.min(self.materials.len() - 1);
        if self.sections.is_empty() {
            self.sections.push(Section::default());
        }
        self.section_index = self.section_index.min(self.sections.len() - 1);
    }
}
