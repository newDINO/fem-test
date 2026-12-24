use std::sync::Arc;

use eframe::egui;
use fem_solver::{BoundaryConditions, DofMap, Mesh, SolveResult, solve};

use crate::picking::pick_nodes_in_rect;
use crate::renderer::{RenderOptions, build_render_data};

use super::FemApp;

impl FemApp {
    pub(super) fn dof_map(&self) -> Option<DofMap> {
        self.mesh
            .as_ref()
            .map(|mesh| DofMap::from_analysis(mesh.nodes.len(), self.analysis))
    }

    pub(super) fn promote_mesh_to_tri6(&mut self) {
        let Some(mesh) = self.mesh.as_ref() else {
            return;
        };
        match mesh.promote_to_tri6() {
            Ok(promoted) => {
                let node_count = promoted.nodes.len();
                let element_count = promoted.elements.len();
                self.mesh = Some(promoted);
                self.result = None;
                self.selection.clear();
                self.error = None;
                self.status = format!(
                    "已升级为二次三角形：{node_count} 个节点、{element_count} 个 Tri6 单元；请重新求解"
                );
                self.sync_editor_from_selection();
                self.mark_dirty();
            }
            Err(error) => {
                self.error = Some(error.to_string());
                self.status = "网格二次化失败".to_owned();
            }
        }
    }

    pub(super) fn promote_mesh_to_tet10(&mut self) {
        let Some(mesh) = self.mesh.as_ref() else {
            return;
        };
        match mesh.promote_to_tet10() {
            Ok(promoted) => {
                let node_count = promoted.nodes.len();
                let element_count = promoted.elements.len();
                self.mesh = Some(promoted);
                self.result = None;
                self.selection.clear();
                self.error = None;
                self.status = format!(
                    "已升级为二次四面体：{node_count} 个节点、{element_count} 个 Tet10 单元；请重新求解"
                );
                self.sync_editor_from_selection();
                self.mark_dirty();
            }
            Err(error) => {
                self.error = Some(error.to_string());
                self.status = "网格二次化失败".to_owned();
            }
        }
    }

    pub(super) fn promote_mesh_to_quad8(&mut self) {
        let Some(mesh) = self.mesh.as_ref() else {
            return;
        };
        match mesh.promote_to_quad8() {
            Ok(promoted) => {
                let node_count = promoted.nodes.len();
                let element_count = promoted.elements.len();
                self.mesh = Some(promoted);
                self.result = None;
                self.selection.clear();
                self.error = None;
                self.status = format!(
                    "已升级为二次四边形：{node_count} 个节点、{element_count} 个 Quad8 单元；请重新求解"
                );
                self.sync_editor_from_selection();
                self.mark_dirty();
            }
            Err(error) => {
                self.error = Some(error.to_string());
                self.status = "网格二次化失败".to_owned();
            }
        }
    }

    pub(super) fn promote_mesh_to_hex20(&mut self) {
        let Some(mesh) = self.mesh.as_ref() else {
            return;
        };
        match mesh.promote_to_hex20() {
            Ok(promoted) => {
                let node_count = promoted.nodes.len();
                let element_count = promoted.elements.len();
                self.mesh = Some(promoted);
                self.result = None;
                self.selection.clear();
                self.error = None;
                self.status = format!(
                    "已升级为二次六面体：{node_count} 个节点、{element_count} 个 Hex20 单元；请重新求解"
                );
                self.sync_editor_from_selection();
                self.mark_dirty();
            }
            Err(error) => {
                self.error = Some(error.to_string());
                self.status = "网格二次化失败".to_owned();
            }
        }
    }

    pub(super) fn deformation_scale_for(mesh: &Mesh, result: &SolveResult) -> f64 {
        let diagonal = mesh
            .bounds()
            .map_or(1.0, |bounds| bounds.diagonal().max(1e-12));
        if result.max_displacement > 1e-30 {
            (diagonal * 0.10 / result.max_displacement).clamp(0.01, 1e6)
        } else {
            1.0
        }
    }

    pub(super) fn sync_editor_from_selection(&mut self) {
        let Some(&node) = self.selection.iter().next() else {
            self.reset_editor_values();
            return;
        };
        let Some(dofs) = self.dof_map() else {
            self.reset_editor_values();
            return;
        };
        let dx = dofs.dof(node, 0);
        let dy = dofs.dof(node, 1);
        self.edit_constrain_x = self.bc.prescribed.contains_key(&dx);
        self.edit_constrain_y = self.bc.prescribed.contains_key(&dy);
        self.edit_ux = self.bc.prescribed.get(&dx).copied().unwrap_or(0.0);
        self.edit_uy = self.bc.prescribed.get(&dy).copied().unwrap_or(0.0);
        self.edit_fx = self.bc.forces.get(&dx).copied().unwrap_or(0.0);
        self.edit_fy = self.bc.forces.get(&dy).copied().unwrap_or(0.0);

        if dofs.dofs_per_node() == 3 {
            let dz = dofs.dof(node, 2);
            self.edit_constrain_z = self.bc.prescribed.contains_key(&dz);
            self.edit_uz = self.bc.prescribed.get(&dz).copied().unwrap_or(0.0);
            self.edit_fz = self.bc.forces.get(&dz).copied().unwrap_or(0.0);
        } else {
            self.edit_constrain_z = false;
            self.edit_uz = 0.0;
            self.edit_fz = 0.0;
        }
    }

    fn reset_editor_values(&mut self) {
        self.edit_constrain_x = false;
        self.edit_constrain_y = false;
        self.edit_constrain_z = false;
        self.edit_ux = 0.0;
        self.edit_uy = 0.0;
        self.edit_uz = 0.0;
        self.edit_fx = 0.0;
        self.edit_fy = 0.0;
        self.edit_fz = 0.0;
    }

    pub(super) fn apply_constraints(&mut self) {
        if self.selection.is_empty() {
            self.error = Some("请先选择节点".to_owned());
            return;
        }
        let Some(dofs) = self.dof_map() else {
            return;
        };
        let selected: Vec<_> = self.selection.iter().copied().collect();
        let constrain_x = self.edit_constrain_x;
        let constrain_y = self.edit_constrain_y;
        let constrain_z = self.edit_constrain_z;
        let (ux, uy, uz) = (self.edit_ux, self.edit_uy, self.edit_uz);
        for node in selected {
            for (component, constrained, value) in [
                (0, constrain_x, ux),
                (1, constrain_y, uy),
                (2, constrain_z, uz),
            ] {
                if component >= dofs.dofs_per_node() {
                    continue;
                }
                let dof = dofs.dof(node, component);
                if constrained {
                    self.bc.set_prescribed(dof, value);
                } else {
                    self.bc.clear_prescribed(dof);
                }
            }
        }
        self.after_bc_change("约束已应用到选中节点");
    }

    pub(super) fn apply_forces(&mut self) {
        if self.selection.is_empty() {
            self.error = Some("请先选择节点".to_owned());
            return;
        }
        let Some(dofs) = self.dof_map() else {
            return;
        };
        let selected: Vec<_> = self.selection.iter().copied().collect();
        let (fx, fy, fz) = (self.edit_fx, self.edit_fy, self.edit_fz);
        for node in selected {
            for (component, value) in [(0, fx), (1, fy), (2, fz)] {
                if component >= dofs.dofs_per_node() {
                    continue;
                }
                self.bc.set_force(dofs.dof(node, component), value);
            }
        }
        self.after_bc_change("节点力已应用到选中节点");
    }

    pub(super) fn clear_selected_constraints(&mut self) {
        let Some(dofs) = self.dof_map() else {
            return;
        };
        let selected: Vec<_> = self.selection.iter().copied().collect();
        for node in selected {
            for dof in dofs.node_dofs(node) {
                self.bc.clear_prescribed(dof);
            }
        }
        self.edit_constrain_x = false;
        self.edit_constrain_y = false;
        self.edit_constrain_z = false;
        self.after_bc_change("已清除选中节点的约束");
    }

    pub(super) fn clear_selected_forces(&mut self) {
        let Some(dofs) = self.dof_map() else {
            return;
        };
        let selected: Vec<_> = self.selection.iter().copied().collect();
        for node in selected {
            for dof in dofs.node_dofs(node) {
                self.bc.clear_force(dof);
            }
        }
        self.edit_fx = 0.0;
        self.edit_fy = 0.0;
        self.edit_fz = 0.0;
        self.after_bc_change("已清除选中节点的力");
    }

    pub(super) fn clear_all_bc(&mut self) {
        self.bc = BoundaryConditions::default();
        self.reset_editor_values();
        self.after_bc_change("已清除全部边界条件");
    }

    pub(super) fn after_bc_change(&mut self, message: &str) {
        self.result = None;
        self.error = None;
        self.status = message.to_owned();
        self.mark_dirty();
    }

    pub(super) fn invalidate_result(&mut self) {
        self.result = None;
        self.mark_dirty();
    }

    pub(super) fn solve_model(&mut self) {
        let diagonal = self
            .mesh
            .as_ref()
            .and_then(Mesh::bounds)
            .map_or(1.0, |b| b.diagonal().max(1e-12));

        let solve_result = match self.build_model() {
            Some(model) => solve(&model, &self.bc),
            None => {
                self.error = Some("请先加载网格".to_owned());
                return;
            }
        };

        match solve_result {
            Ok(result) => {
                self.deformation_scale = if result.max_displacement > 1e-30 {
                    (diagonal * 0.10 / result.max_displacement).clamp(0.01, 1e6)
                } else {
                    1.0
                };
                self.status = format!(
                    "求解完成：最大位移 {:.6e}，最大残差 {:.3e}",
                    result.max_displacement, result.max_residual
                );
                self.error = None;
                self.result = Some(result);
                self.mark_dirty();
            }
            Err(error) => {
                self.result = None;
                self.error = Some(error.to_string());
                self.status = "求解失败".to_owned();
                self.mark_dirty();
            }
        }
    }

    pub(super) fn mark_dirty(&mut self) {
        self.render_revision = self.render_revision.wrapping_add(1);
        let options = RenderOptions {
            show_edges: self.show_edges,
            show_nodes: self.show_nodes,
            show_constraints: self.show_constraints,
            show_forces: self.show_forces,
            show_stress: self.show_stress,
            show_deformed: self.show_deformed,
            deformation_scale: self.deformation_scale,
        };
        let view = self.camera.basis();
        self.render_data = Arc::new(build_render_data(
            self.mesh.as_ref(),
            self.result.as_ref(),
            &self.bc,
            &self.selection,
            options,
            &view,
        ));
    }

    pub(super) fn fit_view(&mut self) {
        self.needs_fit = true;
    }

    pub(super) fn apply_box_selection(
        &mut self,
        rect: egui::Rect,
        viewport: egui::Rect,
        add: bool,
    ) {
        let Some(mesh) = self.mesh.as_ref() else {
            return;
        };
        let hits = pick_nodes_in_rect(mesh, &self.camera, viewport, rect);
        if !add {
            self.selection.clear();
        }
        self.selection.extend(hits);
        self.sync_editor_from_selection();
        self.mark_dirty();
    }
}
