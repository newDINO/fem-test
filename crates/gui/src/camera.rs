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

/// Rotation from the camera-local frame (x = right, y = up, z = eye) to world
/// coordinates, stored as a unit quaternion.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Quat {
    pub w: f64,
    pub x: f64,
    pub y: f64,
    pub z: f64,
}

impl Quat {
    pub const IDENTITY: Self = Self {
        w: 1.0,
        x: 0.0,
        y: 0.0,
        z: 0.0,
    };

    pub fn from_axis_angle(axis: [f64; 3], angle: f64) -> Self {
        let axis = normalize(axis);
        let half = 0.5 * angle;
        let s = half.sin();
        Self {
            w: half.cos(),
            x: axis[0] * s,
            y: axis[1] * s,
            z: axis[2] * s,
        }
        .normalized()
    }

    fn from_basis(right: [f64; 3], up: [f64; 3], eye: [f64; 3]) -> Self {
        let m00 = right[0];
        let m01 = up[0];
        let m02 = eye[0];
        let m10 = right[1];
        let m11 = up[1];
        let m12 = eye[1];
        let m20 = right[2];
        let m21 = up[2];
        let m22 = eye[2];
        let trace = m00 + m11 + m22;
        let q = if trace > 0.0 {
            let s = (trace + 1.0).sqrt() * 2.0;
            Self {
                w: 0.25 * s,
                x: (m21 - m12) / s,
                y: (m02 - m20) / s,
                z: (m10 - m01) / s,
            }
        } else if m00 > m11 && m00 > m22 {
            let s = (1.0 + m00 - m11 - m22).sqrt() * 2.0;
            Self {
                w: (m21 - m12) / s,
                x: 0.25 * s,
                y: (m01 + m10) / s,
                z: (m02 + m20) / s,
            }
        } else if m11 > m22 {
            let s = (1.0 + m11 - m00 - m22).sqrt() * 2.0;
            Self {
                w: (m02 - m20) / s,
                x: (m01 + m10) / s,
                y: 0.25 * s,
                z: (m12 + m21) / s,
            }
        } else {
            let s = (1.0 + m22 - m00 - m11).sqrt() * 2.0;
            Self {
                w: (m10 - m01) / s,
                x: (m02 + m20) / s,
                y: (m12 + m21) / s,
                z: 0.25 * s,
            }
        };
        q.normalized()
    }

    fn normalized(self) -> Self {
        let len = (self.w * self.w + self.x * self.x + self.y * self.y + self.z * self.z).sqrt();
        if !len.is_finite() || len <= 1e-30 {
            Self::IDENTITY
        } else {
            Self {
                w: self.w / len,
                x: self.x / len,
                y: self.y / len,
                z: self.z / len,
            }
        }
    }

    fn rotate(self, v: [f64; 3]) -> [f64; 3] {
        let q = [self.x, self.y, self.z];
        let t = cross(q, v);
        let t = [2.0 * t[0], 2.0 * t[1], 2.0 * t[2]];
        let q_cross_t = cross(q, t);
        [
            v[0] + self.w * t[0] + q_cross_t[0],
            v[1] + self.w * t[1] + q_cross_t[1],
            v[2] + self.w * t[2] + q_cross_t[2],
        ]
    }
}

impl std::ops::Mul for Quat {
    type Output = Self;

    fn mul(self, rhs: Self) -> Self::Output {
        Self {
            w: self.w * rhs.w - self.x * rhs.x - self.y * rhs.y - self.z * rhs.z,
            x: self.w * rhs.x + self.x * rhs.w + self.y * rhs.z - self.z * rhs.y,
            y: self.w * rhs.y - self.x * rhs.z + self.y * rhs.w + self.z * rhs.x,
            z: self.w * rhs.z + self.x * rhs.y - self.y * rhs.x + self.z * rhs.w,
        }
    }
}

/// How right-drag input is mapped to a 3D rotation. Both modes store the
/// orientation as a quaternion, so neither has a gimbal-lock singularity or an
/// elevation clamp.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum RotationMode {
    /// Horizontal drag yaws around world +Z; vertical drag pitches around the
    /// camera's right axis. The view can cross the poles.
    Orbit,
    /// Both drag axes rotate around the camera's local up/right axes, allowing
    /// arbitrary roll and free trackball rotation.
    Trackball,
}

impl RotationMode {
    pub const ALL: [Self; 2] = [Self::Orbit, Self::Trackball];

    pub const fn label(self) -> &'static str {
        match self {
            Self::Orbit => "轨道（世界 Z 轴）",
            Self::Trackball => "轨迹球（自由旋转）",
        }
    }

    pub const fn description(self) -> &'static str {
        match self {
            Self::Orbit => {
                "水平拖动绕世界 Z 轴旋转，垂直拖动绕相机右轴旋转；采用四元数，可越过极点"
            }
            Self::Trackball => {
                "绕相机自身的上/右轴自由旋转，可翻滚并越过极点；按住 Shift 右键水平拖动绕视线滚转"
            }
        }
    }
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub enum CameraMode {
    /// Look down +Z at the XY plane; matches the 2D workflow.
    Planar,
    /// 3D orientation stored as a unit quaternion.
    Quaternion(Quat),
}

/// Orthographic camera for both planar and 3D views.
#[derive(Clone, Copy, Debug)]
pub struct Camera {
    pub target: [f64; 3],
    /// Screen pixels per world unit.
    pub scale: f64,
    pub mode: CameraMode,
    pub rotation_mode: RotationMode,
}

impl Default for Camera {
    fn default() -> Self {
        Self {
            target: [0.0, 0.0, 0.0],
            scale: 50.0,
            mode: CameraMode::Planar,
            rotation_mode: RotationMode::Orbit,
        }
    }
}

fn default_orientation() -> Quat {
    let yaw = -55.0_f64.to_radians();
    let elevation = 30.0_f64.to_radians();
    let ce = elevation.cos();
    let se = elevation.sin();
    let eye = [ce * yaw.cos(), ce * yaw.sin(), se];
    let forward = [-eye[0], -eye[1], -eye[2]];
    let right = normalize(cross(forward, [0.0, 0.0, 1.0]));
    let up = normalize(cross(right, forward));
    Quat::from_basis(right, up, eye)
}

impl Camera {
    pub fn orbital() -> Self {
        Self {
            target: [0.0, 0.0, 0.0],
            scale: 50.0,
            mode: CameraMode::Quaternion(default_orientation()),
            rotation_mode: RotationMode::Orbit,
        }
    }

    pub fn set_planar(&mut self) {
        self.mode = CameraMode::Planar;
    }

    pub fn set_orbital_default(&mut self) {
        if matches!(self.mode, CameraMode::Planar) {
            self.mode = CameraMode::Quaternion(default_orientation());
        }
    }

    pub fn is_planar(&self) -> bool {
        matches!(self.mode, CameraMode::Planar)
    }

    pub fn set_rotation_mode(&mut self, mode: RotationMode) {
        self.rotation_mode = mode;
    }

    pub fn basis(&self) -> ViewBasis {
        let (right, up, eye) = match self.mode {
            CameraMode::Planar => ([1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]),
            CameraMode::Quaternion(orientation) => (
                orientation.rotate([1.0, 0.0, 0.0]),
                orientation.rotate([0.0, 1.0, 0.0]),
                orientation.rotate([0.0, 0.0, 1.0]),
            ),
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

    pub fn rotate(&mut self, delta: egui::Vec2) {
        let dx = delta.x as f64 * 0.01;
        let dy = delta.y as f64 * 0.01;
        if !dx.is_finite() || !dy.is_finite() {
            return;
        }
        let rotation_mode = self.rotation_mode;
        if let CameraMode::Quaternion(orientation) = &mut self.mode {
            let pitch = Quat::from_axis_angle([1.0, 0.0, 0.0], -dy);
            let updated = match rotation_mode {
                RotationMode::Orbit => {
                    let yaw = Quat::from_axis_angle([0.0, 0.0, 1.0], -dx);
                    yaw * *orientation * pitch
                }
                RotationMode::Trackball => {
                    let yaw = Quat::from_axis_angle([0.0, 1.0, 0.0], -dx);
                    *orientation * yaw * pitch
                }
            };
            *orientation = updated.normalized();
        }
    }

    /// Roll around the current view direction (camera-local +Z). Only enabled
    /// in trackball mode; horizontal drag controls the roll angle.
    pub fn roll(&mut self, delta_x: f32) {
        if self.rotation_mode != RotationMode::Trackball {
            return;
        }
        let angle = -(delta_x as f64) * 0.01;
        if !angle.is_finite() {
            return;
        }
        if let CameraMode::Quaternion(orientation) = &mut self.mode {
            *orientation =
                (*orientation * Quat::from_axis_angle([0.0, 0.0, 1.0], angle)).normalized();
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
            rotation_mode: RotationMode::Orbit,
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
            rotation_mode: RotationMode::Orbit,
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
            rotation_mode: RotationMode::Orbit,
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
    fn assert_vec3_close(actual: [f64; 3], expected: [f64; 3], eps: f64) {
        for i in 0..3 {
            assert!(
                (actual[i] - expected[i]).abs() < eps,
                "component {i}: actual {actual:?}, expected {expected:?}"
            );
        }
    }

    fn assert_basis_valid(basis: &ViewBasis) {
        for v in [basis.right, basis.up, basis.eye] {
            assert!((dot(v, v) - 1.0).abs() < 1e-12);
        }
        assert!(dot(basis.right, basis.up).abs() < 1e-12);
        assert!(dot(basis.right, basis.eye).abs() < 1e-12);
        assert!(dot(basis.up, basis.eye).abs() < 1e-12);
        let handed = cross(basis.right, basis.up);
        assert_vec3_close(handed, basis.eye, 1e-12);
    }

    fn quaternion_camera(orientation: Quat, rotation_mode: RotationMode) -> Camera {
        Camera {
            target: [0.0; 3],
            scale: 50.0,
            mode: CameraMode::Quaternion(orientation),
            rotation_mode,
        }
    }

    #[test]
    fn orbital_default_matches_legacy_yaw_and_elevation() {
        let basis = Camera::orbital().basis();
        let yaw = -55.0_f64.to_radians();
        let elevation = 30.0_f64.to_radians();
        let ce = elevation.cos();
        let se = elevation.sin();
        assert_vec3_close(basis.eye, [ce * yaw.cos(), ce * yaw.sin(), se], 1e-12);
        assert_vec3_close(basis.right, [-yaw.sin(), yaw.cos(), 0.0], 1e-12);
        assert_vec3_close(basis.up, [-se * yaw.cos(), -se * yaw.sin(), ce], 1e-12);
        assert_basis_valid(&basis);
    }

    #[test]
    fn orbit_rotation_can_cross_the_pole_without_an_elevation_clamp() {
        let mut camera = Camera::orbital();
        // Starting at 30 degrees elevation, a vertical drag raises the camera
        // to 110 degrees, crossing straight over +Z.
        let drag_degrees = 80.0_f64;
        camera.rotate(egui::vec2(0.0, (drag_degrees.to_radians() / 0.01) as f32));
        let basis = camera.basis();
        let yaw = -55.0_f64.to_radians();
        let elevation = 110.0_f64.to_radians();
        let ce = elevation.cos();
        let se = elevation.sin();
        assert_vec3_close(basis.eye, [ce * yaw.cos(), ce * yaw.sin(), se], 1e-6);
        assert_basis_valid(&basis);
    }

    #[test]
    fn trackball_rotation_is_quaternion_based_and_allows_roll() {
        let mut camera = quaternion_camera(Quat::IDENTITY, RotationMode::Trackball);
        camera.rotate(egui::vec2(0.0, (std::f64::consts::FRAC_PI_2 / 0.01) as f32));
        camera.rotate(egui::vec2((std::f64::consts::FRAC_PI_2 / 0.01) as f32, 0.0));
        let basis = camera.basis();
        assert_vec3_close(basis.right, [0.0, 1.0, 0.0], 1e-6);
        assert_vec3_close(basis.up, [0.0, 0.0, -1.0], 1e-6);
        assert_vec3_close(basis.eye, [-1.0, 0.0, 0.0], 1e-6);
        assert_basis_valid(&basis);
    }

    #[test]
    fn repeated_rotation_stays_orthonormal_in_both_modes() {
        let deltas = [
            egui::vec2(37.0, -21.0),
            egui::vec2(-83.0, 64.0),
            egui::vec2(120.0, 250.0),
            egui::vec2(-15.0, -310.0),
        ];
        for rotation_mode in RotationMode::ALL {
            let mut camera = Camera::orbital();
            camera.set_rotation_mode(rotation_mode);
            for step in 0..500 {
                camera.rotate(deltas[step % deltas.len()]);
                assert_basis_valid(&camera.basis());
            }
        }
    }
    #[test]
    fn trackball_roll_rotates_around_the_view_axis() {
        let mut camera = quaternion_camera(Quat::IDENTITY, RotationMode::Trackball);
        let degrees = 90.0_f64;
        camera.roll((degrees.to_radians() / 0.01) as f32);
        let basis = camera.basis();
        assert_vec3_close(basis.right, [0.0, -1.0, 0.0], 1e-6);
        assert_vec3_close(basis.up, [1.0, 0.0, 0.0], 1e-6);
        assert_vec3_close(basis.eye, [0.0, 0.0, 1.0], 1e-6);
        assert_basis_valid(&basis);
    }

    #[test]
    fn roll_keeps_the_view_direction_in_an_arbitrary_orientation() {
        let mut camera = quaternion_camera(Quat::IDENTITY, RotationMode::Trackball);
        camera.rotate(egui::vec2(53.0, -31.0));
        let before = camera.basis();
        camera.roll(73.0);
        let after = camera.basis();
        assert_vec3_close(after.eye, before.eye, 1e-12);
        assert_basis_valid(&after);
    }

    #[test]
    fn roll_is_ignored_outside_trackball_mode() {
        let mut orbit = Camera::orbital();
        let orbit_before = orbit.mode;
        orbit.roll(120.0);
        assert_eq!(orbit.mode, orbit_before);

        let mut planar = Camera::default();
        let planar_before = planar.mode;
        planar.roll(120.0);
        assert_eq!(planar.mode, planar_before);
        assert_basis_valid(&planar.basis());
    }
}
