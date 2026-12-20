use eframe::egui;
use fem_solver::Bounds3;

fn dot(a: [f64; 3], b: [f64; 3]) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

fn cross(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}

fn normalize(v: [f64; 3]) -> [f64; 3] {
    let len = dot(v, v).sqrt();
    if len <= 1e-30 {
        [1.0, 0.0, 0.0]
    } else {
        [v[0] / len, v[1] / len, v[2] / len]
    }
}

/// Orthographic view basis used by both rendering and picking.
#[derive(Clone, Copy, Debug)]
pub struct ViewBasis {
    pub target: [f64; 3],
    /// Camera-right axis in world coordinates.
    pub right: [f64; 3],
    /// Camera-up axis in world coordinates.
    pub up: [f64; 3],
    /// Unit vector from the target towards the camera.
    pub eye: [f64; 3],
    /// Screen pixels per world unit.
    pub scale: f64,
}

impl ViewBasis {
    pub fn view_coords(&self, p: [f64; 3]) -> [f64; 3] {
        let relative = [
            p[0] - self.target[0],
            p[1] - self.target[1],
            p[2] - self.target[2],
        ];
        [
            dot(relative, self.right),
            dot(relative, self.up),
            dot(relative, self.eye),
        ]
    }

    pub fn world_to_screen(&self, p: [f64; 3], viewport: egui::Rect) -> egui::Pos2 {
        let camera = self.view_coords(p);
        egui::pos2(
            viewport.center().x + (camera[0] * self.scale) as f32,
            viewport.center().y - (camera[1] * self.scale) as f32,
        )
    }
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub enum CameraMode {
    /// Look down +Z at the XY plane; matches the 2D workflow.
    Planar,
    /// Orbit around the target using an azimuth and elevation in radians.
    Orbit { yaw: f64, elevation: f64 },
}

/// Orthographic camera for both planar and 3D views.
#[derive(Clone, Copy, Debug)]
pub struct Camera {
    pub target: [f64; 3],
    /// Screen pixels per world unit.
    pub scale: f64,
    pub mode: CameraMode,
}

impl Default for Camera {
    fn default() -> Self {
        Self {
            target: [0.0, 0.0, 0.0],
            scale: 50.0,
            mode: CameraMode::Planar,
        }
    }
}

impl Camera {
    pub fn orbital() -> Self {
        Self {
            target: [0.0, 0.0, 0.0],
            scale: 50.0,
            mode: CameraMode::Orbit {
                yaw: -55.0_f64.to_radians(),
                elevation: 30.0_f64.to_radians(),
            },
        }
    }

    pub fn set_planar(&mut self) {
        self.mode = CameraMode::Planar;
    }

    pub fn set_orbital_default(&mut self) {
        if matches!(self.mode, CameraMode::Planar) {
            self.mode = CameraMode::Orbit {
                yaw: -55.0_f64.to_radians(),
                elevation: 30.0_f64.to_radians(),
            };
        }
    }

    pub fn is_planar(&self) -> bool {
        matches!(self.mode, CameraMode::Planar)
    }

    pub fn basis(&self) -> ViewBasis {
        let (right, up, eye) = match self.mode {
            CameraMode::Planar => ([1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]),
            CameraMode::Orbit { yaw, elevation } => {
                let ce = elevation.cos();
                let se = elevation.sin();
                let eye = [ce * yaw.cos(), ce * yaw.sin(), se];
                let forward = [-eye[0], -eye[1], -eye[2]];
                let world_up = [0.0, 0.0, 1.0];
                let right = normalize(cross(forward, world_up));
                let up = normalize(cross(right, forward));
                (right, up, eye)
            }
        };
        ViewBasis {
            target: self.target,
            right,
            up,
            eye,
            scale: self.scale,
        }
    }

    pub fn world_to_screen(&self, p: [f64; 3], viewport: egui::Rect) -> egui::Pos2 {
        self.basis().world_to_screen(p, viewport)
    }

    /// World point under a screen position on the plane through the target
    /// perpendicular to the view direction. For planar cameras this is the
    /// usual XY-plane point.
    pub fn screen_to_plane(&self, p: egui::Pos2, viewport: egui::Rect) -> [f64; 3] {
        let basis = self.basis();
        let x = (p.x - viewport.center().x) as f64 / self.scale;
        let y = -(p.y - viewport.center().y) as f64 / self.scale;
        [
            basis.target[0] + basis.right[0] * x + basis.up[0] * y,
            basis.target[1] + basis.right[1] * x + basis.up[1] * y,
            basis.target[2] + basis.right[2] * x + basis.up[2] * y,
        ]
    }

    pub fn fit(&mut self, bounds: Bounds3, viewport: egui::Rect) {
        let basis = self.basis();
        let mut min_r = f64::INFINITY;
        let mut max_r = f64::NEG_INFINITY;
        let mut min_u = f64::INFINITY;
        let mut max_u = f64::NEG_INFINITY;
        let mut min_eye = f64::INFINITY;
        let mut max_eye = f64::NEG_INFINITY;
        for &x in &[bounds.min[0], bounds.max[0]] {
            for &y in &[bounds.min[1], bounds.max[1]] {
                for &z in &[bounds.min[2], bounds.max[2]] {
                    let p = [x, y, z];
                    let r = dot(p, basis.right);
                    let u = dot(p, basis.up);
                    let e = dot(p, basis.eye);
                    min_r = min_r.min(r);
                    max_r = max_r.max(r);
                    min_u = min_u.min(u);
                    max_u = max_u.max(u);
                    min_eye = min_eye.min(e);
                    max_eye = max_eye.max(e);
                }
            }
        }
        let mid_r = 0.5 * (min_r + max_r);
        let mid_u = 0.5 * (min_u + max_u);
        let mid_eye = 0.5 * (min_eye + max_eye);
        self.target = [
            basis.right[0] * mid_r + basis.up[0] * mid_u + basis.eye[0] * mid_eye,
            basis.right[1] * mid_r + basis.up[1] * mid_u + basis.eye[1] * mid_eye,
            basis.right[2] * mid_r + basis.up[2] * mid_u + basis.eye[2] * mid_eye,
        ];

        let width = (max_r - min_r).max(1e-12);
        let height = (max_u - min_u).max(1e-12);
        let w = viewport.width().max(1.0) as f64;
        let h = viewport.height().max(1.0) as f64;
        let scale = (w / width).min(h / height) / 1.15;
        self.scale = if scale.is_finite() && scale > 0.0 {
            scale.clamp(1e-9, 1e12)
        } else {
            50.0
        };
    }

    pub fn pan(&mut self, delta: egui::Vec2) {
        let basis = self.basis();
        let dx = delta.x as f64 / self.scale;
        let dy = delta.y as f64 / self.scale;
        for c in 0..3 {
            self.target[c] += -basis.right[c] * dx + basis.up[c] * dy;
        }
    }

    pub fn zoom_at(&mut self, factor: f64, cursor: egui::Pos2, viewport: egui::Rect) {
        if !factor.is_finite() || factor <= 0.0 {
            return;
        }
        let anchor = self.screen_to_plane(cursor, viewport);
        let new_scale = (self.scale * factor).clamp(1e-9, 1e12);
        let dx = (cursor.x - viewport.center().x) as f64 / new_scale;
        let dy = -(cursor.y - viewport.center().y) as f64 / new_scale;
        let basis = self.basis();
        self.scale = new_scale;
        for c in 0..3 {
            self.target[c] = anchor[c] - basis.right[c] * dx - basis.up[c] * dy;
        }
    }

    pub fn orbit(&mut self, delta: egui::Vec2) {
        if let CameraMode::Orbit { yaw, elevation } = &mut self.mode {
            *yaw -= delta.x as f64 * 0.01;
            *elevation = (*elevation + delta.y as f64 * 0.01).clamp(-1.5, 1.5);
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn viewport() -> egui::Rect {
        egui::Rect::from_min_size(egui::Pos2::ZERO, egui::vec2(200.0, 100.0))
    }

    #[test]
    fn planar_world_positive_y_maps_to_screen_up() {
        let camera = Camera {
            target: [0.0; 3],
            scale: 10.0,
            mode: CameraMode::Planar,
        };
        let above = camera.world_to_screen([0.0, 1.0, 0.0], viewport());
        let below = camera.world_to_screen([0.0, -1.0, 0.0], viewport());
        assert!((above.y - 40.0).abs() < 1e-6);
        assert!((below.y - 60.0).abs() < 1e-6);
        assert!(above.y < below.y);
    }

    #[test]
    fn pan_moves_the_scene_with_the_pointer() {
        let mut camera = Camera {
            target: [0.0; 3],
            scale: 10.0,
            mode: CameraMode::Planar,
        };
        let before = camera.world_to_screen([0.0, 0.0, 0.0], viewport());
        let drag = egui::vec2(5.0, 7.0);
        camera.pan(drag);
        let after = camera.world_to_screen([0.0, 0.0, 0.0], viewport());
        assert!((after.x - before.x - drag.x).abs() < 1e-4);
        assert!((after.y - before.y - drag.y).abs() < 1e-4);
    }

    #[test]
    fn zoom_keeps_the_world_point_under_the_cursor() {
        let mut camera = Camera {
            target: [1.0, 2.0, 0.0],
            scale: 10.0,
            mode: CameraMode::Planar,
        };
        let cursor = egui::pos2(123.0, 45.0);
        let before = camera.screen_to_plane(cursor, viewport());
        camera.zoom_at(1.7, cursor, viewport());
        let after = camera.screen_to_plane(cursor, viewport());
        assert!((after[0] - before[0]).abs() < 1e-9);
        assert!((after[1] - before[1]).abs() < 1e-9);
    }

    #[test]
    fn orbital_camera_is_orthographic_and_projects_along_its_basis() {
        let camera = Camera::orbital();
        let basis = camera.basis();
        assert!((dot(basis.right, basis.right) - 1.0).abs() < 1e-12);
        assert!((dot(basis.up, basis.up) - 1.0).abs() < 1e-12);
        assert!((dot(basis.eye, basis.eye) - 1.0).abs() < 1e-12);
        assert!(dot(basis.right, basis.up).abs() < 1e-12);
        // Moving along the view direction does not move the screen point.
        let p = [1.0, 2.0, 3.0];
        let along_eye = [
            p[0] + basis.eye[0] * 5.0,
            p[1] + basis.eye[1] * 5.0,
            p[2] + basis.eye[2] * 5.0,
        ];
        let a = camera.world_to_screen(p, viewport());
        let b = camera.world_to_screen(along_eye, viewport());
        assert!((a.x - b.x).abs() < 1e-4 && (a.y - b.y).abs() < 1e-4);
    }
}
