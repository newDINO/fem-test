mod dialogs;
mod files;
mod model;
mod sidebar;
mod viewport;

use std::collections::BTreeSet;
use std::sync::Arc;

use eframe::egui;
use fem_import::{DropAxis, ImportReport};
use fem_solver::{
    BoundaryConditions, ElementKind, Material, Mesh, NodeId, PlaneModel, Section,
    SectionAssignment, SectionId, SolveResult,
};

use crate::camera::Camera2d;
use crate::platform::{self, FileRef};
use crate::renderer::{RenderData, ViewportGpu};

fn mesh_summary(mesh: &Mesh) -> String {
    let tri3 = mesh.count_kind(ElementKind::Tri3);
    let tri6 = mesh.count_kind(ElementKind::Tri6);
    match (tri3, tri6) {
        (n, 0) => format!("{} 节点 / {n} 个 Tri3 单元", mesh.nodes.len()),
        (0, n) => format!("{} 节点 / {n} 个 Tri6 单元", mesh.nodes.len()),
        (a, b) => format!(
            "{} 节点 / {} 个单元（{a} 个 Tri3，{b} 个 Tri6）",
            mesh.nodes.len(),
            mesh.elements.len()
        ),
    }
}

pub struct FemApp {
    drop_axis: DropAxis,
    stl_source: Option<FileRef>,
    project: Option<FileRef>,
    show_stl_dialog: bool,
    file_task: Option<platform::FileTask>,
    mesh: Option<Mesh>,
    report: Option<ImportReport>,
    plane_model: PlaneModel,
    materials: Vec<Material>,
    material_index: usize,
    sections: Vec<Section>,
    section_index: usize,
    element_sections: SectionAssignment,
    bc: BoundaryConditions,
    result: Option<SolveResult>,
    selection: BTreeSet<NodeId>,
    box_select_origin: Option<egui::Pos2>,
    box_select_current: Option<egui::Pos2>,
    camera: Camera2d,
    needs_fit: bool,
    show_edges: bool,
    show_nodes: bool,
    show_constraints: bool,
    show_forces: bool,
    show_stress: bool,
    show_deformed: bool,
    deformation_scale: f64,
    render_data: Arc<RenderData>,
    render_revision: u64,
    cursor_world: Option<[f64; 2]>,
    status: String,
    error: Option<String>,
    edit_constrain_x: bool,
    edit_constrain_y: bool,
    edit_ux: f64,
    edit_uy: f64,
    edit_fx: f64,
    edit_fy: f64,
}

impl FemApp {
    pub fn new(cc: &eframe::CreationContext<'_>) -> Self {
        cc.egui_ctx.set_theme(egui::Theme::Light);
        let render_state = cc
            .wgpu_render_state
            .as_ref()
            .expect("this application requires the wgpu renderer");
        let gpu = ViewportGpu::new(&render_state.device, render_state.target_format);
        render_state.renderer.write().callback_resources.insert(gpu);

        let mut app = Self {
            drop_axis: DropAxis::Z,
            stl_source: None,
            project: None,
            show_stl_dialog: false,
            file_task: None,
            mesh: None,
            report: None,
            plane_model: PlaneModel::PlaneStress,
            materials: vec![Material::default()],
            material_index: 0,
            sections: vec![Section::default()],
            section_index: 0,
            element_sections: SectionAssignment::Uniform(SectionId(0)),
            bc: BoundaryConditions::default(),
            result: None,
            selection: BTreeSet::new(),
            box_select_origin: None,
            box_select_current: None,
            camera: Camera2d::default(),
            needs_fit: true,
            show_edges: true,
            show_nodes: true,
            show_constraints: true,
            show_forces: true,
            show_stress: true,
            show_deformed: true,
            deformation_scale: 1.0,
            render_data: Arc::new(RenderData::default()),
            render_revision: 0,
            cursor_world: None,
            status: "打开 .fem 项目或 .stl 网格开始".to_owned(),
            error: None,
            edit_constrain_x: false,
            edit_constrain_y: false,
            edit_ux: 0.0,
            edit_uy: 0.0,
            edit_fx: 0.0,
            edit_fy: 0.0,
        };

        // Embed the sample so the web build can start without a filesystem.
        const SAMPLE_STL: &[u8] = include_bytes!("../../../assets/plate.stl");
        let source = FileRef::embedded("plate.stl", SAMPLE_STL);
        app.load_stl_source(source, SAMPLE_STL);
        app
    }
}

impl eframe::App for FemApp {
    fn ui(&mut self, ui: &mut egui::Ui, _frame: &mut eframe::Frame) {
        self.poll_file_task();

        let dropped = ui.ctx().input(|i| i.raw.dropped_files.first().cloned());
        if let Some(file) = dropped {
            if self.file_task.is_none() {
                self.error = None;
                self.status = "正在读取拖入的文件…".to_owned();
                let task = platform::open_dropped(ui.ctx(), file);
                self.start_file_task(task);
            } else {
                self.status = "请等待当前文件任务完成".to_owned();
            }
        }

        let (open_shortcut, save_shortcut) = ui.ctx().input(|i| {
            (
                i.modifiers.command && i.key_pressed(egui::Key::O),
                i.modifiers.command && i.key_pressed(egui::Key::S),
            )
        });
        if open_shortcut {
            self.open_dialog(ui.ctx());
        }
        if save_shortcut {
            self.save(ui.ctx(), false);
        }

        egui::Panel::top("top").show(ui, |ui| {
            ui.horizontal(|ui| {
                ui.heading("FEM 2D Prototype");
                if ui.button("适应视图").clicked() {
                    self.fit_view();
                }
                if ui.button("清除选择").clicked() {
                    self.selection.clear();
                    self.sync_editor_from_selection();
                    self.mark_dirty();
                }
                if let Some(mesh) = &self.mesh {
                    ui.separator();
                    ui.label(mesh_summary(mesh));
                }
            });
        });

        egui::Panel::bottom("status").show(ui, |ui| {
            ui.horizontal(|ui| {
                if let Some(mesh) = &self.mesh {
                    ui.label(mesh_summary(mesh));
                }
                ui.label("单位：无（保持单位一致）");
                if let Some(p) = self.cursor_world {
                    ui.label(format!("坐标 ({:.4}, {:.4})", p[0], p[1]));
                }
                if let Some(error) = &self.error {
                    ui.colored_label(egui::Color32::from_rgb(235, 90, 70), error);
                } else {
                    ui.label(&self.status);
                }
                if self.file_task.is_some() {
                    ui.spinner();
                }
            });
        });

        egui::Panel::left("left")
            .default_size(330.0)
            .resizable(true)
            .show(ui, |ui| {
                egui::ScrollArea::vertical().show(ui, |ui| {
                    self.side_panel(ui);
                });
            });

        egui::CentralPanel::default().show(ui, |ui| {
            self.viewport_ui(ui);
        });

        if self.show_stl_dialog {
            let ctx = ui.ctx().clone();
            self.stl_import_dialog(&ctx);
        }

        // egui only repaints on input by default. A pending web task (file
        // picker or download) completes outside of egui, so keep polling it.
        if self.file_task.is_some() {
            ui.ctx()
                .request_repaint_after(std::time::Duration::from_millis(50));
        }
    }
}
