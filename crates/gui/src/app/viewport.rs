use eframe::egui;
use eframe::egui_wgpu;
use fem_solver::Mesh;

use crate::camera::RotationMode;
use crate::picking::pick_node;
use crate::renderer::ViewportCallback;

use super::FemApp;

impl FemApp {
    pub(super) fn viewport_ui(&mut self, ui: &mut egui::Ui) {
        let size = ui.available_size();
        if size.x < 2.0 || size.y < 2.0 {
            return;
        }

        let (rect, response) = ui.allocate_exact_size(size, egui::Sense::click_and_drag());

        if self.mesh.is_none() {
            ui.painter().text(
                rect.center(),
                egui::Align2::CENTER_CENTER,
                "打开 .fem 项目或 .stl 平面网格，然后选择节点设置约束和力",
                egui::FontId::proportional(18.0),
                egui::Color32::from_gray(150),
            );
            return;
        }

        if self.needs_fit {
            if let Some(bounds) = self.mesh.as_ref().and_then(Mesh::bounds) {
                self.camera.fit(bounds, rect);
            }
            self.needs_fit = false;
        }

        if response.dragged_by(egui::PointerButton::Middle) {
            self.camera.pan(response.drag_delta());
        }
        if response.dragged_by(egui::PointerButton::Secondary) {
            if self.analysis.is_3d() {
                let roll = self.camera.rotation_mode == RotationMode::Trackball
                    && ui.input(|i| i.modifiers.shift);
                if roll {
                    self.camera.roll(response.drag_delta().x);
                } else {
                    self.camera.rotate(response.drag_delta());
                }
                self.mark_dirty();
            } else {
                self.camera.pan(response.drag_delta());
            }
        }

        if response.hovered() {
            let scroll = ui.input(|i| i.smooth_scroll_delta.y);
            if scroll.abs() > 0.0
                && let Some(cursor) = response.hover_pos()
            {
                let factor = (scroll as f64 * 0.002).exp();
                self.camera.zoom_at(factor, cursor, rect);
            }
        }

        let toggle = ui.input(|i| i.modifiers.shift || i.modifiers.ctrl || i.modifiers.command);

        if response.drag_started_by(egui::PointerButton::Primary) {
            let origin = ui.input(|i| i.pointer.press_origin());
            self.box_select_origin = origin;
            self.box_select_current = origin.or_else(|| response.interact_pointer_pos());
        }
        if response.dragged_by(egui::PointerButton::Primary)
            && let Some(cursor) = response.interact_pointer_pos()
        {
            self.box_select_current = Some(cursor);
        }
        if response.drag_stopped_by(egui::PointerButton::Primary) {
            let origin = self.box_select_origin.take();
            let end = self.box_select_current.take();
            if let (Some(origin), Some(end)) = (origin, end) {
                self.apply_box_selection(egui::Rect::from_two_pos(origin, end), rect, toggle);
            }
        }

        if response.clicked()
            && let Some(cursor) = response.interact_pointer_pos()
        {
            let hit = self
                .mesh
                .as_ref()
                .and_then(|mesh| pick_node(mesh, &self.camera, rect, cursor, 10.0));
            match hit {
                Some(node) => {
                    if toggle {
                        if !self.selection.remove(&node) {
                            self.selection.insert(node);
                        }
                    } else {
                        self.selection.clear();
                        self.selection.insert(node);
                    }
                    self.sync_editor_from_selection();
                    self.mark_dirty();
                }
                None => {
                    if !toggle && !self.selection.is_empty() {
                        self.selection.clear();
                        self.sync_editor_from_selection();
                        self.mark_dirty();
                    }
                }
            }
        }

        self.cursor_world = response
            .hover_pos()
            .map(|p| self.camera.screen_to_plane(p, rect));

        let callback = ViewportCallback {
            data: self.render_data.clone(),
            view: self.camera.basis(),
            viewport: [rect.width(), rect.height()],
            revision: self.render_revision,
        };
        ui.painter()
            .add(egui_wgpu::Callback::new_paint_callback(rect, callback));

        if response.dragged_by(egui::PointerButton::Primary)
            && let (Some(origin), Some(current)) = (self.box_select_origin, self.box_select_current)
        {
            let selection_rect = egui::Rect::from_two_pos(origin, current).intersect(rect);
            if selection_rect.is_positive() {
                ui.painter().rect(
                    selection_rect,
                    0.0,
                    egui::Color32::from_rgba_unmultiplied(80, 140, 255, 28),
                    egui::Stroke::new(1.0, egui::Color32::from_rgb(120, 175, 255)),
                    egui::StrokeKind::Inside,
                );
            }
        }

        let hint = if self.analysis.is_3d() {
            if self.camera.rotation_mode == RotationMode::Trackball {
                "左键点击/拖拽框选节点 · Shift/Ctrl 追加 · 中键平移 · 右键旋转 · Shift+右键水平拖动滚转 · 滚轮缩放"
            } else {
                "左键点击/拖拽框选节点 · Shift/Ctrl 追加 · 中键平移 · 右键旋转 · 滚轮缩放"
            }
        } else {
            "左键点击/拖拽框选节点 · Shift/Ctrl 追加 · 中键/右键平移 · 滚轮缩放"
        };
        ui.painter().text(
            rect.left_top() + egui::vec2(12.0, 10.0),
            egui::Align2::LEFT_TOP,
            hint,
            egui::FontId::proportional(12.0),
            egui::Color32::from_gray(120),
        );
    }
}
