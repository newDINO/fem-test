use eframe::egui;
use fem_solver::{
    Analysis, Element, MaterialExt, MaterialId, NodeId, PlaneModel, SectionAssignment, SectionExt,
};

use super::FemApp;

fn plane_model_label(model: PlaneModel) -> &'static str {
    match model {
        PlaneModel::PlaneStress => "平面应力",
        PlaneModel::PlaneStrain => "平面应变",
    }
}

fn section_assignment_label(assignment: &SectionAssignment) -> String {
    match assignment {
        SectionAssignment::Uniform(section) => format!("均一（截面 #{}）", section.0),
        SectionAssignment::PerElement(sections) => {
            format!("逐单元（{} 个单元）", sections.len())
        }
    }
}

impl FemApp {
    pub(super) fn side_panel(&mut self, ui: &mut egui::Ui) {
        let busy = self.file_task.is_some();
        let has_mesh = self.mesh.is_some();
        ui.heading("文件");
        ui.horizontal(|ui| {
            if ui
                .add_enabled(!busy, egui::Button::new("打开…"))
                .on_hover_text("打开 .fem 项目、2D 平面 STL 或 3D 封闭实体 STL（Ctrl/Cmd+O），也可直接拖入窗口")
                .clicked()
            {
                self.open_dialog(ui.ctx());
            }
            let save_hint = match &self.project {
                Some(file) => format!("保存到 {}（Ctrl/Cmd+S）", file.display()),
                None => "保存为 .fem 项目（Ctrl/Cmd+S）".to_owned(),
            };
            if ui
                .add_enabled(has_mesh && !busy, egui::Button::new("保存"))
                .on_hover_text(save_hint)
                .clicked()
            {
                self.save(ui.ctx(), false);
            }
            if ui
                .add_enabled(has_mesh && !busy, egui::Button::new("另存为…"))
                .on_hover_text("选择新路径保存 .fem 项目")
                .clicked()
            {
                self.save(ui.ctx(), true);
            }
            if ui
                .add_enabled(!busy, egui::Button::new("示例…"))
                .on_hover_text("打开示例选择窗口")
                .clicked()
            {
                self.show_example_dialog = true;
            }
        });

        if has_mesh {
            ui.separator();
            ui.heading("网格");
            if self.analysis.is_3d() {
                let can_promote = self.mesh.as_ref().is_some_and(|mesh| {
                    !mesh.elements.is_empty()
                        && mesh
                            .elements
                            .iter()
                            .all(|element| matches!(element, Element::Tet4(_)))
                });
                if ui
                    .add_enabled(can_promote, egui::Button::new("升级为二次四面体（T10）"))
                    .on_disabled_hover_text("只有线性四面体（Tet4）网格可以升级为二次四面体")
                    .clicked()
                {
                    self.promote_mesh_to_tet10();
                }
                let can_promote_hex = self.mesh.as_ref().is_some_and(|mesh| {
                    !mesh.elements.is_empty()
                        && mesh
                            .elements
                            .iter()
                            .all(|element| matches!(element, Element::Hex8(_)))
                });
                if ui
                    .add_enabled(
                        can_promote_hex,
                        egui::Button::new("升级为二次六面体（H20）"),
                    )
                    .on_disabled_hover_text("只有线性六面体（Hex8）网格可以升级为二次六面体")
                    .clicked()
                {
                    self.promote_mesh_to_hex20();
                }
            } else {
                let can_promote = self.mesh.as_ref().is_some_and(|mesh| {
                    !mesh.elements.is_empty()
                        && mesh
                            .elements
                            .iter()
                            .all(|element| matches!(element, Element::Tri3(_)))
                });
                if ui
                    .add_enabled(can_promote, egui::Button::new("升级为二次三角形（T6）"))
                    .on_disabled_hover_text("只有线性三角形（Tri3）网格可以升级为二次三角形")
                    .clicked()
                {
                    self.promote_mesh_to_tri6();
                }
                let can_promote_quad = self.mesh.as_ref().is_some_and(|mesh| {
                    !mesh.elements.is_empty()
                        && mesh
                            .elements
                            .iter()
                            .all(|element| matches!(element, Element::Quad4(_)))
                });
                if ui
                    .add_enabled(
                        can_promote_quad,
                        egui::Button::new("升级为二次四边形（Q8）"),
                    )
                    .on_disabled_hover_text("只有线性四边形（Quad4）网格可以升级为二次四边形")
                    .clicked()
                {
                    self.promote_mesh_to_quad8();
                }
            }
            ui.small(
                "二次化会为每条边插入共享中点节点；原有节点上的边界条件保留，结果需重新求解。",
            );

            ui.separator();
            ui.heading("显示");
            let mut changed = false;
            ui.horizontal(|ui| {
                changed |= ui.checkbox(&mut self.show_edges, "网格边").changed();
                changed |= ui.checkbox(&mut self.show_nodes, "节点").changed();
            });
            ui.horizontal(|ui| {
                changed |= ui.checkbox(&mut self.show_constraints, "约束").changed();
                changed |= ui.checkbox(&mut self.show_forces, "节点力").changed();
            });
            if self.result.is_some() {
                ui.horizontal(|ui| {
                    changed |= ui.checkbox(&mut self.show_stress, "应力云图").changed();
                    changed |= ui.checkbox(&mut self.show_deformed, "变形").changed();
                });
                ui.horizontal(|ui| {
                    ui.label("变形放大");
                    changed |= ui
                        .add_enabled(
                            self.show_deformed,
                            egui::DragValue::new(&mut self.deformation_scale).speed(0.1),
                        )
                        .changed();
                });
            }
            if changed {
                self.mark_dirty();
            }
        }

        ui.separator();
        ui.heading("材料");
        self.ensure_material_library();
        if self.materials.len() > 1 {
            ui.horizontal(|ui| {
                ui.label("编辑材料");
                egui::ComboBox::from_id_salt("material_index")
                    .selected_text(format!("#{}", self.material_index))
                    .show_ui(ui, |ui| {
                        for index in 0..self.materials.len() {
                            ui.selectable_value(
                                &mut self.material_index,
                                index,
                                format!("#{index}"),
                            );
                        }
                    });
            });
        }
        ui.small(format!(
            "材料库 {} 个；截面 {} 个；单元分配：{}",
            self.materials.len(),
            self.sections.len(),
            section_assignment_label(&self.element_sections)
        ));

        let mut material_changed = false;
        let material_index = self.material_index.min(self.materials.len() - 1);
        {
            let material = &mut self.materials[material_index];
            if let Some(isotropic) = material.isotropic_material_mut() {
                ui.horizontal(|ui| {
                    ui.label("E");
                    material_changed |= ui
                        .add(egui::DragValue::new(&mut isotropic.youngs_modulus).speed(100.0))
                        .changed();
                });
                ui.horizontal(|ui| {
                    ui.label("ν");
                    material_changed |= ui
                        .add(egui::DragValue::new(&mut isotropic.poisson_ratio).speed(0.005))
                        .changed();
                });
            } else if let Some(anisotropic) = material.anisotropic_material() {
                ui.small(format!(
                    "各向异性（{}），刚度由外部 .fem 提供",
                    plane_model_label(anisotropic.plane_model)
                ));
                for row in &anisotropic.stiffness {
                    ui.monospace(format!(
                        "{:>12.4e} {:>12.4e} {:>12.4e}",
                        row[0], row[1], row[2]
                    ));
                }
            }
        }

        if let Analysis::Plane(plane_model) = self.analysis {
            let mut selected_plane_model = plane_model;
            egui::ComboBox::from_id_salt("plane_model")
                .selected_text(plane_model_label(selected_plane_model))
                .show_ui(ui, |ui| {
                    for option in [PlaneModel::PlaneStress, PlaneModel::PlaneStrain] {
                        ui.selectable_value(
                            &mut selected_plane_model,
                            option,
                            plane_model_label(option),
                        );
                    }
                });
            if selected_plane_model != plane_model {
                self.analysis = Analysis::Plane(selected_plane_model);
                material_changed = true;
            }
            ui.small("平面应力 / 平面应变是全局分析设置。");
            if plane_model == PlaneModel::PlaneStrain {
                ui.small("平面应变按单位厚度计算，截面厚度被忽略。");
            }
        } else {
            ui.small(
                "三维实体分析（Tet4/Tet10/Hex8/Hex20）：每个节点 3 个自由度，截面厚度不参与计算。",
            );
        }

        ui.separator();
        ui.heading("截面");
        if self.sections.len() > 1 {
            ui.horizontal(|ui| {
                ui.label("编辑截面");
                egui::ComboBox::from_id_salt("section_index")
                    .selected_text(format!("#{}", self.section_index))
                    .show_ui(ui, |ui| {
                        for index in 0..self.sections.len() {
                            ui.selectable_value(
                                &mut self.section_index,
                                index,
                                format!("#{index}"),
                            );
                        }
                    });
            });
        }
        let material_options: Vec<(MaterialId, String)> = self
            .materials
            .iter()
            .enumerate()
            .map(|(index, _)| (MaterialId(index as u32), format!("#{index}")))
            .collect();
        let section_index = self.section_index.min(self.sections.len() - 1);
        let plane_stress = matches!(self.analysis, Analysis::Plane(PlaneModel::PlaneStress));
        {
            let section = &mut self.sections[section_index];
            ui.horizontal(|ui| {
                ui.label("材料");
                egui::ComboBox::from_id_salt("section_material")
                    .selected_text(format!("#{}", section.material.0))
                    .show_ui(ui, |ui| {
                        for (material, label) in &material_options {
                            material_changed |= ui
                                .selectable_value(&mut section.material, *material, label)
                                .changed();
                        }
                    });
            });
            ui.horizontal(|ui| {
                ui.label("厚度");
                material_changed |= ui
                    .add_enabled(
                        plane_stress,
                        egui::DragValue::new(&mut section.thickness).speed(0.1),
                    )
                    .changed();
            });
        }

        if material_changed {
            self.error = None;
            self.status = "材料或截面已修改，需要重新求解".to_owned();
            self.invalidate_result();
        }
        for (index, material) in self.materials.iter().enumerate() {
            if let Err(error) = material.validate(self.analysis) {
                ui.colored_label(
                    egui::Color32::from_rgb(220, 80, 60),
                    format!("材料 #{index}：{error}"),
                );
            }
        }
        for (index, section) in self.sections.iter().enumerate() {
            if let Err(error) = section.validate(self.analysis) {
                ui.colored_label(
                    egui::Color32::from_rgb(220, 80, 60),
                    format!("截面 #{index}：{error}"),
                );
            }
        }

        ui.separator();
        ui.heading("节点边界条件");
        let selected_nodes: Vec<NodeId> = self.selection.iter().copied().collect();
        if selected_nodes.is_empty() {
            ui.label("在视口中点击节点或拖拽框选；Shift/Ctrl 可追加选择。");
        } else {
            let preview = selected_nodes
                .iter()
                .take(8)
                .map(|n| n.0.to_string())
                .collect::<Vec<_>>()
                .join(", ");
            let suffix = if selected_nodes.len() > 8 { " …" } else { "" };
            ui.label(format!(
                "选中 {} 个节点：{preview}{suffix}",
                selected_nodes.len()
            ));
            ui.small("多个节点时按下面的值批量应用。");

            ui.horizontal(|ui| {
                ui.checkbox(&mut self.edit_constrain_x, "约束 Ux");
                ui.add(egui::DragValue::new(&mut self.edit_ux).speed(0.01));
            });
            ui.horizontal(|ui| {
                ui.checkbox(&mut self.edit_constrain_y, "约束 Uy");
                ui.add(egui::DragValue::new(&mut self.edit_uy).speed(0.01));
            });
            if self.analysis.is_3d() {
                ui.horizontal(|ui| {
                    ui.checkbox(&mut self.edit_constrain_z, "约束 Uz");
                    ui.add(egui::DragValue::new(&mut self.edit_uz).speed(0.01));
                });
            }
            if ui.button("应用约束").clicked() {
                self.apply_constraints();
            }
            if ui.button("清除选中节点约束").clicked() {
                self.clear_selected_constraints();
            }

            ui.horizontal(|ui| {
                ui.label("Fx");
                ui.add(egui::DragValue::new(&mut self.edit_fx).speed(1.0));
                ui.label("Fy");
                ui.add(egui::DragValue::new(&mut self.edit_fy).speed(1.0));
                if self.analysis.is_3d() {
                    ui.label("Fz");
                    ui.add(egui::DragValue::new(&mut self.edit_fz).speed(1.0));
                }
            });
            if ui.button("应用节点力").clicked() {
                self.apply_forces();
            }
            if ui.button("清除选中节点力").clicked() {
                self.clear_selected_forces();
            }
        }
        ui.horizontal(|ui| {
            ui.small(format!("约束 DOF：{}", self.bc.prescribed.len()));
            ui.small(format!("周期连接：{}", self.bc.link_count()));
            ui.small(format!("载荷 DOF：{}", self.bc.forces.len()));
        });
        if ui.button("清除全部边界条件").clicked() {
            self.clear_all_bc();
        }

        ui.separator();
        ui.heading("求解");
        if ui
            .add_enabled(
                self.mesh.is_some(),
                egui::Button::new("求解").min_size(egui::vec2(120.0, 28.0)),
            )
            .clicked()
        {
            self.solve_model();
        }
        ui.small("单位：无。请保证 E、几何尺寸、厚度、力使用同一套一致单位。");

        if let Some(result) = &self.result {
            ui.separator();
            ui.heading("结果");
            let max_vm = result.max_von_mises();
            ui.label(format!("最大位移：{:.6e}", result.max_displacement));
            ui.label(format!("最大残差：{:.3e}", result.max_residual));
            ui.label(format!("最大 von Mises：{:.6e}", max_vm));
        }
    }
}
