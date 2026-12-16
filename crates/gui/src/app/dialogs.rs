use eframe::egui;
use fem_import::DropAxis;

use super::FemApp;

impl FemApp {
    pub(super) fn stl_import_dialog(&mut self, ctx: &egui::Context) {
        let mut close = false;
        let modal = egui::Modal::new(egui::Id::unique("stl_import_dialog")).show(ctx, |ui| {
            ui.set_min_width(380.0);
            ui.heading("STL 导入");
            if let Some(source) = &self.stl_source {
                ui.small(format!("文件：{}", source.display()));
            }
            ui.add_space(4.0);
            ui.horizontal(|ui| {
                ui.label("丢弃轴");
                egui::ComboBox::from_id_salt("drop_axis")
                    .selected_text(self.drop_axis.label())
                    .show_ui(ui, |ui| {
                        for axis in [DropAxis::X, DropAxis::Y, DropAxis::Z] {
                            ui.selectable_value(&mut self.drop_axis, axis, axis.label());
                        }
                    });
                if ui.button("重新导入").clicked() {
                    self.reload_stl();
                }
            });
            ui.small("重新导入会按当前丢弃轴重建网格，并清除边界条件与结果。");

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
            if let Some(error) = &self.error {
                ui.add_space(4.0);
                ui.colored_label(egui::Color32::from_rgb(235, 90, 70), error);
            }

            ui.add_space(8.0);
            ui.horizontal(|ui| {
                if ui.button("完成").clicked() {
                    close = true;
                }
            });
        });
        let should_close = modal.should_close();
        if close || should_close {
            self.show_stl_dialog = false;
        }
    }
}
