use eframe::egui;
use fem_import::{DropAxis, StlImportMode};

use crate::platform::FileRef;

use super::FemApp;

/// An STL file whose import dialog is open. The file is only processed when
/// the user confirms the selected mode; until then no mesh is replaced.
pub(super) struct StlImportState {
    pub(super) source: FileRef,
    pub(super) imported_mode: Option<StlImportMode>,
}

impl FemApp {
    pub(super) fn stl_import_dialog(&mut self, ctx: &egui::Context) {
        let source_display = self.stl_dialog.as_ref().map(|state| state.source.display());
        let imported_mode = self
            .stl_dialog
            .as_ref()
            .and_then(|state| state.imported_mode);
        let has_imported = imported_mode.is_some();
        let mut do_import = false;
        let mut close = false;
        let modal = egui::Modal::new(egui::Id::unique("stl_import_dialog")).show(ctx, |ui| {
            ui.set_min_width(420.0);
            ui.heading("STL 导入");
            if let Some(display) = &source_display {
                ui.small(format!("文件：{display}"));
            }
            ui.add_space(4.0);
            ui.horizontal(|ui| {
                ui.label("方式");
                for mode in [StlImportMode::Plane2D, StlImportMode::Solid3D] {
                    ui.selectable_value(&mut self.stl_mode, mode, mode.label());
                }
            });

            if self.stl_mode == StlImportMode::Plane2D {
                ui.horizontal(|ui| {
                    ui.label("丢弃轴");
                    egui::ComboBox::from_id_salt("drop_axis")
                        .selected_text(self.drop_axis.label())
                        .show_ui(ui, |ui| {
                            for axis in [DropAxis::X, DropAxis::Y, DropAxis::Z] {
                                ui.selectable_value(&mut self.drop_axis, axis, axis.label());
                            }
                        });
                });
                ui.small("导入/重新导入会按当前丢弃轴重建网格，并清除边界条件与结果。");
            } else {
                ui.small(
                    "增量 Delaunay 只对表面顶点做无约束四面体化，不插入内部节点，也不做约束边界恢复。",
                );
                ui.small(
                    "凸/规则表面会生成与输入表面一致的边界；非凸表面会移除质心在实体外的四面体，保留近似边界。",
                );
                ui.horizontal(|ui| {
                    ui.label("内部采样分辨率");
                    ui.add(
                        egui::DragValue::new(&mut self.solid_interior_resolution)
                            .speed(1)
                            .range(0..=100),
                    );
                    ui.label("最小质量阈值");
                    ui.add(
                        egui::DragValue::new(&mut self.solid_min_quality)
                            .speed(0.001)
                            .range(0.0..=1.0),
                    );
                });
                ui.small(
                    "分辨率 0 = 仅表面顶点；>0 在实体内部按网格撒点以细分内部单元。质量阈值 >0 时低于阈值会导入失败（0 = 不检查）。",
                );
                ui.small("修改参数后点击“导入/重新导入”；空腔/多壳、非流形、开放表面或数值失败仍会导入失败，并清空边界条件与结果。");
            }

            if ui
                .button(if has_imported { "重新导入" } else { "导入" })
                .clicked()
            {
                do_import = true;
            }

            if imported_mode == Some(self.stl_mode) {
                match self.stl_mode {
                    StlImportMode::Plane2D => {
                        if let Some(report) = &self.report {
                            ui.add_space(4.0);
                            ui.small(format!(
                                "三角形 {} → {}，顶点 {} → {}，退化 {}，重复 {}",
                                report.source_triangles,
                                report.imported_triangles,
                                report.source_vertices,
                                report.welded_vertices,
                                report.skipped_degenerate,
                                report.skipped_duplicate
                            ));
                            ui.small(format!(
                                "丢 {} 轴跨度 {:.3e}，面内对角线 {:.3e}",
                                report.drop_axis.label(),
                                report.dropped_span,
                                report.in_plane_diagonal
                            ));
                        }
                    }
                    StlImportMode::Solid3D => {
                        if let Some(report) = &self.solid_report {
                            ui.add_space(4.0);
                            ui.small(format!(
                                "三角形 {} → {}，顶点 {} → {}，退化 {}，重复 {}，翻转 {}",
                                report.source_triangles,
                                report.imported_triangles,
                                report.source_vertices,
                                report.welded_vertices,
                                report.skipped_degenerate,
                                report.skipped_duplicate,
                                report.flipped_triangles
                            ));
                            ui.small(format!(
                                "Tet4 {} 个，移除外部 {} 个，内部采样点 {} 个",
                                report.tetrahedra,
                                report.removed_exterior_tetrahedra,
                                report.interior_points
                            ));
                            ui.small(format!(
                                "体积 {:.6e} / 表面 {:.6e}，最小单元质量 {:.3e}（正四面体 = 1）",
                                report.mesh_volume, report.input_volume, report.min_tet_quality
                            ));
                            if report.surface_conforming {
                                ui.small("表面一致性：与输入三角表面一致。");
                            } else {
                                ui.small("表面一致性：近似边界（非约束四面体化，边界不与输入三角形逐一对应）。");
                            }
                        }
                    }
                }
            }
            if let Some(error) = &self.error {
                ui.add_space(4.0);
                ui.colored_label(egui::Color32::from_rgb(235, 90, 70), error);
            }

            ui.add_space(8.0);
            ui.horizontal(|ui| {
                if ui
                    .button(if has_imported { "完成" } else { "取消" })
                    .clicked()
                {
                    close = true;
                }
            });
        });
        if do_import {
            self.import_stl();
        }
        let should_close = modal.should_close();
        if close || should_close {
            let was_imported = self
                .stl_dialog
                .as_ref()
                .is_some_and(|state| state.imported_mode.is_some());
            self.stl_dialog = None;
            if !was_imported {
                self.error = None;
                self.status = "已取消 STL 导入".to_owned();
            }
        }
    }
}
