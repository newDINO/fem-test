//! Viewport rendering split into CPU scene construction and GPU resources.
//!
//! `scene` turns the mesh, results and boundary conditions into colored
//! triangles and lines; `gpu` uploads those vertices and draws them through an
//! egui-wgpu paint callback.

mod gpu;
mod scene;

pub use gpu::{ViewportCallback, ViewportGpu};
pub use scene::{RenderData, RenderOptions, Vertex, build_render_data};
