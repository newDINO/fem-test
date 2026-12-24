use eframe::egui;

use super::FemApp;

enum ExampleChoice {
    SolidCantilever,
    SolidHexCantilever,
    PlanePlate,
    PlaneQuadCantilever,
}

impl FemApp {
    pub(super) fn example_dialog(&mut self, ctx: &egui::Context) {
        let mut choice = None;
        let mut close = false;
        let modal = egui::Modal::new(egui::Id::unique("example_dialog")).show(ctx, |ui| {
            ui.set_min_width(420.0);
            ui.heading("选择示例");
            ui.add_space(4.0);
            ui.small("加载示例会替换当前网格、边界条件和结果。");
            ui.add_space(8.0);

            let button_width = ui.available_width();
            if ui
                .add(egui::Button::new("3D 四面体悬臂梁").min_size(egui::vec2(button_width, 28.0)))
                .clicked()
            {
                choice = Some(ExampleChoice::SolidCantilever);
            }
            ui.small("程序生成的 6×2×2 规则长方体 Tet4 网格，已预置左端固定与右端 -Y 分布载荷。");
            ui.add_space(8.0);

            if ui
                .add(egui::Button::new("3D 六面体悬臂梁").min_size(egui::vec2(button_width, 28.0)))
                .clicked()
            {
                choice = Some(ExampleChoice::SolidHexCantilever);
            }
            ui.small("程序生成的 6×2×2 规则长方体 Hex8 网格，已预置左端固定与右端 -Y 分布载荷。");
            ui.add_space(8.0);

            if ui
                .add(egui::Button::new("2D 平面薄板").min_size(egui::vec2(button_width, 28.0)))
                .clicked()
            {
                choice = Some(ExampleChoice::PlanePlate);
            }
            ui.small("内置 assets/plate.stl 的 10×4 矩形板，按 2D 平面薄片导入。");
            ui.add_space(8.0);

            if ui
                .add(egui::Button::new("2D 四边形悬臂梁").min_size(egui::vec2(button_width, 28.0)))
                .clicked()
            {
                choice = Some(ExampleChoice::PlaneQuadCantilever);
            }
            ui.small("程序生成的 8×2 规则矩形 Quad4 网格，已预置左端固定与右端 -Y 分布载荷。");

            ui.add_space(8.0);
            ui.separator();
            if ui.button("取消").clicked() {
                close = true;
            }
        });

        if let Some(choice) = choice {
            self.show_example_dialog = false;
            match choice {
                ExampleChoice::SolidCantilever => self.load_3d_example(),
                ExampleChoice::SolidHexCantilever => self.load_3d_hex_example(),
                ExampleChoice::PlanePlate => self.load_2d_example(),
                ExampleChoice::PlaneQuadCantilever => self.load_2d_quad_example(),
            }
        } else if close || modal.should_close() {
            self.show_example_dialog = false;
        }
    }
}
