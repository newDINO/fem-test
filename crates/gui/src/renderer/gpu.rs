//! GPU resources and egui-wgpu paint callback for the viewport.

use std::borrow::Cow;
use std::sync::Arc;

use crate::camera::ViewBasis;
use bytemuck::{Pod, Zeroable};
use eframe::egui;
use eframe::egui_wgpu::{self, wgpu};

use super::scene::{RenderData, Vertex};

#[repr(C)]
#[derive(Clone, Copy, Pod, Zeroable)]
struct Uniforms {
    center: [f32; 3],
    scale: f32,
    right: [f32; 3],
    _pad1: f32,
    up: [f32; 3],
    _pad2: f32,
    viewport: [f32; 2],
    _pad3: [f32; 2],
}

impl Uniforms {
    fn from_view(view: &ViewBasis, viewport: [f32; 2]) -> Self {
        Self {
            center: view.target.map(|v| v as f32),
            scale: view.scale as f32,
            right: view.right.map(|v| v as f32),
            _pad1: 0.0,
            up: view.up.map(|v| v as f32),
            _pad2: 0.0,
            viewport: [viewport[0].max(1.0), viewport[1].max(1.0)],
            _pad3: [0.0; 2],
        }
    }
}

pub struct ViewportGpu {
    fill_pipeline: wgpu::RenderPipeline,
    line_pipeline: wgpu::RenderPipeline,
    uniform_buffer: wgpu::Buffer,
    bind_group: wgpu::BindGroup,
    fill_buffer: wgpu::Buffer,
    fill_capacity: u64,
    fill_count: u32,
    line_buffer: wgpu::Buffer,
    line_capacity: u64,
    line_count: u32,
    last_revision: u64,
}

impl ViewportGpu {
    pub fn new(device: &wgpu::Device, target_format: wgpu::TextureFormat) -> Self {
        let shader = device.create_shader_module(wgpu::ShaderModuleDescriptor {
            label: Some("fem viewport shader"),
            source: wgpu::ShaderSource::Wgsl(Cow::Borrowed(include_str!("render_shader.wgsl"))),
        });

        let bind_group_layout = device.create_bind_group_layout(&wgpu::BindGroupLayoutDescriptor {
            label: Some("fem viewport bind group layout"),
            entries: &[wgpu::BindGroupLayoutEntry {
                binding: 0,
                visibility: wgpu::ShaderStages::VERTEX,
                ty: wgpu::BindingType::Buffer {
                    ty: wgpu::BufferBindingType::Uniform,
                    has_dynamic_offset: false,
                    min_binding_size: None,
                },
                count: None,
            }],
        });

        let uniform_buffer = device.create_buffer(&wgpu::BufferDescriptor {
            label: Some("fem viewport uniforms"),
            size: std::mem::size_of::<Uniforms>() as u64,
            usage: wgpu::BufferUsages::UNIFORM | wgpu::BufferUsages::COPY_DST,
            mapped_at_creation: false,
        });

        let bind_group = device.create_bind_group(&wgpu::BindGroupDescriptor {
            label: Some("fem viewport bind group"),
            layout: &bind_group_layout,
            entries: &[wgpu::BindGroupEntry {
                binding: 0,
                resource: uniform_buffer.as_entire_binding(),
            }],
        });

        let pipeline_layout = device.create_pipeline_layout(&wgpu::PipelineLayoutDescriptor {
            label: Some("fem viewport pipeline layout"),
            bind_group_layouts: &[Some(&bind_group_layout)],
            immediate_size: 0,
        });

        let attributes = wgpu::vertex_attr_array![0 => Float32x3, 1 => Float32x4];
        let vertex_layout = wgpu::VertexBufferLayout {
            array_stride: std::mem::size_of::<Vertex>() as u64,
            step_mode: wgpu::VertexStepMode::Vertex,
            attributes: &attributes,
        };

        let make_pipeline = |label: &str, topology: wgpu::PrimitiveTopology| {
            device.create_render_pipeline(&wgpu::RenderPipelineDescriptor {
                label: Some(label),
                layout: Some(&pipeline_layout),
                vertex: wgpu::VertexState {
                    module: &shader,
                    entry_point: Some("vs_main"),
                    compilation_options: wgpu::PipelineCompilationOptions::default(),
                    buffers: &[Some(vertex_layout.clone())],
                },
                fragment: Some(wgpu::FragmentState {
                    module: &shader,
                    entry_point: Some("fs_main"),
                    compilation_options: wgpu::PipelineCompilationOptions::default(),
                    targets: &[Some(wgpu::ColorTargetState {
                        format: target_format,
                        blend: Some(wgpu::BlendState::ALPHA_BLENDING),
                        write_mask: wgpu::ColorWrites::ALL,
                    })],
                }),
                primitive: wgpu::PrimitiveState {
                    topology,
                    strip_index_format: None,
                    front_face: wgpu::FrontFace::Ccw,
                    cull_mode: None,
                    unclipped_depth: false,
                    polygon_mode: wgpu::PolygonMode::Fill,
                    conservative: false,
                },
                depth_stencil: None,
                multisample: wgpu::MultisampleState::default(),
                multiview_mask: None,
                cache: None,
            })
        };

        let fill_pipeline =
            make_pipeline("fem viewport fill", wgpu::PrimitiveTopology::TriangleList);
        let line_pipeline = make_pipeline("fem viewport lines", wgpu::PrimitiveTopology::LineList);

        let empty_buffer = |label: &str| {
            device.create_buffer(&wgpu::BufferDescriptor {
                label: Some(label),
                size: 4,
                usage: wgpu::BufferUsages::VERTEX | wgpu::BufferUsages::COPY_DST,
                mapped_at_creation: false,
            })
        };

        Self {
            fill_pipeline,
            line_pipeline,
            uniform_buffer,
            bind_group,
            fill_buffer: empty_buffer("fem viewport fill vertices"),
            fill_capacity: 4,
            fill_count: 0,
            line_buffer: empty_buffer("fem viewport line vertices"),
            line_capacity: 4,
            line_count: 0,
            last_revision: u64::MAX,
        }
    }

    fn upload_vertices(
        device: &wgpu::Device,
        queue: &wgpu::Queue,
        buffer: &mut wgpu::Buffer,
        capacity: &mut u64,
        data: &[Vertex],
    ) {
        let bytes = bytemuck::cast_slice(data);
        if bytes.len() as u64 > *capacity {
            *capacity = (bytes.len() as u64).max(4);
            *buffer = device.create_buffer(&wgpu::BufferDescriptor {
                label: Some("fem viewport vertex buffer"),
                size: *capacity,
                usage: wgpu::BufferUsages::VERTEX | wgpu::BufferUsages::COPY_DST,
                mapped_at_creation: false,
            });
        }
        if !bytes.is_empty() {
            queue.write_buffer(buffer, 0, bytes);
        }
    }

    fn upload(&mut self, device: &wgpu::Device, queue: &wgpu::Queue, data: &RenderData) {
        Self::upload_vertices(
            device,
            queue,
            &mut self.fill_buffer,
            &mut self.fill_capacity,
            &data.fill,
        );
        self.fill_count = data.fill.len() as u32;

        Self::upload_vertices(
            device,
            queue,
            &mut self.line_buffer,
            &mut self.line_capacity,
            &data.lines,
        );
        self.line_count = data.lines.len() as u32;
    }

    fn draw<'a>(&self, pass: &mut wgpu::RenderPass<'a>) {
        pass.set_bind_group(0, &self.bind_group, &[]);

        if self.fill_count > 0 {
            pass.set_pipeline(&self.fill_pipeline);
            pass.set_vertex_buffer(0, self.fill_buffer.slice(..));
            pass.draw(0..self.fill_count, 0..1);
        }
        if self.line_count > 0 {
            pass.set_pipeline(&self.line_pipeline);
            pass.set_vertex_buffer(0, self.line_buffer.slice(..));
            pass.draw(0..self.line_count, 0..1);
        }
    }
}

#[derive(Clone)]
pub struct ViewportCallback {
    pub data: Arc<RenderData>,
    pub view: ViewBasis,
    pub viewport: [f32; 2],
    pub revision: u64,
}

impl egui_wgpu::CallbackTrait for ViewportCallback {
    fn prepare(
        &self,
        device: &wgpu::Device,
        queue: &wgpu::Queue,
        _screen_descriptor: &egui_wgpu::ScreenDescriptor,
        _egui_encoder: &mut wgpu::CommandEncoder,
        callback_resources: &mut egui_wgpu::CallbackResources,
    ) -> Vec<wgpu::CommandBuffer> {
        if let Some(gpu) = callback_resources.get_mut::<ViewportGpu>() {
            if gpu.last_revision != self.revision {
                gpu.upload(device, queue, &self.data);
                gpu.last_revision = self.revision;
            }
            let uniforms = Uniforms::from_view(&self.view, self.viewport);
            queue.write_buffer(&gpu.uniform_buffer, 0, bytemuck::bytes_of(&uniforms));
        }
        Vec::new()
    }

    fn paint(
        &self,
        _info: egui::PaintCallbackInfo,
        render_pass: &mut wgpu::RenderPass<'static>,
        callback_resources: &egui_wgpu::CallbackResources,
    ) {
        if let Some(gpu) = callback_resources.get::<ViewportGpu>() {
            gpu.draw(render_pass);
        }
    }
}

#[cfg(test)]
mod tests {
    use std::future::Future;
    use std::task::{Context, Poll};

    use super::{Uniforms, ViewportGpu};
    use crate::camera::ViewBasis;
    use crate::renderer::scene::{RenderData, Vertex};
    use eframe::egui_wgpu::wgpu;

    fn block_on<F: Future>(future: F) -> F::Output {
        let mut context = Context::from_waker(std::task::Waker::noop());
        let mut future = std::pin::pin!(future);
        loop {
            match future.as_mut().poll(&mut context) {
                Poll::Ready(value) => return value,
                Poll::Pending => std::thread::sleep(std::time::Duration::from_millis(2)),
            }
        }
    }

    /// Smoke test for the WGSL shader and the wgpu pipeline descriptors.
    /// Skips silently when the machine exposes no usable adapter.
    #[test]
    fn creates_pipeline_on_available_adapter() {
        let instance =
            wgpu::Instance::new(wgpu::InstanceDescriptor::new_without_display_handle().with_env());
        let adapter = block_on(instance.request_adapter(&wgpu::RequestAdapterOptions {
            power_preference: wgpu::PowerPreference::LowPower,
            compatible_surface: None,
            force_fallback_adapter: false,
            apply_limit_buckets: false,
        }));
        let Ok(adapter) = adapter else {
            eprintln!("no wgpu adapter available; skipping pipeline smoke test");
            return;
        };

        let descriptor = wgpu::DeviceDescriptor {
            label: Some("fem-gui pipeline test device"),
            ..Default::default()
        };
        let Ok((device, _queue)) = block_on(adapter.request_device(&descriptor)) else {
            eprintln!("could not create a wgpu device; skipping pipeline smoke test");
            return;
        };

        let scope = device.push_error_scope(wgpu::ErrorFilter::Validation);
        let gpu = ViewportGpu::new(&device, wgpu::TextureFormat::Bgra8UnormSrgb);
        drop(gpu);
        let error = block_on(scope.pop());
        assert!(error.is_none(), "pipeline validation error: {error:?}");
    }

    /// Render one triangle and read it back, to pin down the world-to-clip
    /// mapping. A vertically mirrored viewport would swap the two samples.
    #[test]
    fn renders_world_positive_y_upwards() {
        let instance =
            wgpu::Instance::new(wgpu::InstanceDescriptor::new_without_display_handle().with_env());
        let Ok(adapter) = block_on(instance.request_adapter(&wgpu::RequestAdapterOptions {
            power_preference: wgpu::PowerPreference::LowPower,
            compatible_surface: None,
            force_fallback_adapter: false,
            apply_limit_buckets: false,
        })) else {
            eprintln!("no wgpu adapter available; skipping orientation test");
            return;
        };
        let Ok((device, queue)) = block_on(adapter.request_device(&wgpu::DeviceDescriptor {
            label: Some("fem-gui orientation test device"),
            ..Default::default()
        })) else {
            eprintln!("could not create a wgpu device; skipping orientation test");
            return;
        };

        const SIZE: u32 = 64;
        const SCALE: f32 = 16.0;
        const COLOR: [f32; 4] = [1.0, 0.0, 0.0, 1.0];
        let format = wgpu::TextureFormat::Rgba8UnormSrgb;
        let view = ViewBasis {
            target: [0.0; 3],
            right: [1.0, 0.0, 0.0],
            up: [0.0, 1.0, 0.0],
            eye: [0.0, 0.0, 1.0],
            scale: SCALE as f64,
        };

        let mut gpu = ViewportGpu::new(&device, format);
        gpu.upload(
            &device,
            &queue,
            &RenderData {
                fill: vec![
                    Vertex {
                        position: [-1.0, -1.0, 0.0],
                        color: COLOR,
                    },
                    Vertex {
                        position: [1.0, -1.0, 0.0],
                        color: COLOR,
                    },
                    Vertex {
                        position: [1.0, 1.0, 0.0],
                        color: COLOR,
                    },
                ],
                lines: Vec::new(),
            },
        );

        let uniforms = Uniforms::from_view(&view, [SIZE as f32, SIZE as f32]);
        queue.write_buffer(&gpu.uniform_buffer, 0, bytemuck::bytes_of(&uniforms));

        let texture = device.create_texture(&wgpu::TextureDescriptor {
            label: Some("orientation test target"),
            size: wgpu::Extent3d {
                width: SIZE,
                height: SIZE,
                depth_or_array_layers: 1,
            },
            mip_level_count: 1,
            sample_count: 1,
            dimension: wgpu::TextureDimension::D2,
            format,
            usage: wgpu::TextureUsages::RENDER_ATTACHMENT | wgpu::TextureUsages::COPY_SRC,
            view_formats: &[],
        });
        let view = texture.create_view(&wgpu::TextureViewDescriptor::default());

        let mut encoder = device.create_command_encoder(&wgpu::CommandEncoderDescriptor {
            label: Some("orientation test encoder"),
        });
        {
            let mut pass = encoder.begin_render_pass(&wgpu::RenderPassDescriptor {
                label: Some("orientation test pass"),
                color_attachments: &[Some(wgpu::RenderPassColorAttachment {
                    view: &view,
                    depth_slice: None,
                    resolve_target: None,
                    ops: wgpu::Operations {
                        load: wgpu::LoadOp::Clear(wgpu::Color::BLACK),
                        store: wgpu::StoreOp::Store,
                    },
                })],
                depth_stencil_attachment: None,
                timestamp_writes: None,
                occlusion_query_set: None,
                multiview_mask: None,
            });
            gpu.draw(&mut pass);
        }

        let bytes_per_row = SIZE * 4; // 256, already a multiple of COPY_BYTES_PER_ROW_ALIGNMENT.
        let readback = device.create_buffer(&wgpu::BufferDescriptor {
            label: Some("orientation test readback"),
            size: (bytes_per_row * SIZE) as u64,
            usage: wgpu::BufferUsages::COPY_DST | wgpu::BufferUsages::MAP_READ,
            mapped_at_creation: false,
        });
        encoder.copy_texture_to_buffer(
            wgpu::TexelCopyTextureInfo {
                texture: &texture,
                mip_level: 0,
                origin: wgpu::Origin3d::ZERO,
                aspect: wgpu::TextureAspect::All,
            },
            wgpu::TexelCopyBufferInfo {
                buffer: &readback,
                layout: wgpu::TexelCopyBufferLayout {
                    offset: 0,
                    bytes_per_row: Some(bytes_per_row),
                    rows_per_image: Some(SIZE),
                },
            },
            wgpu::Extent3d {
                width: SIZE,
                height: SIZE,
                depth_or_array_layers: 1,
            },
        );
        queue.submit([encoder.finish()]);

        let slice = readback.slice(..);
        let (sender, receiver) = std::sync::mpsc::channel();
        slice.map_async(wgpu::MapMode::Read, move |result| {
            let _ = sender.send(result);
        });
        device
            .poll(wgpu::PollType::Wait {
                submission_index: None,
                timeout: None,
            })
            .expect("device poll");
        receiver.recv().expect("map callback").expect("buffer map");

        let pixels = slice.get_mapped_range().expect("mapped range");
        let pixel = |x: u32, y: u32| -> [u8; 4] {
            let i = (y * bytes_per_row + x * 4) as usize;
            [pixels[i], pixels[i + 1], pixels[i + 2], pixels[i + 3]]
        };

        // The triangle covers screen coordinates with x + y > 64, i.e. the
        // upper-right half. World +Y must land near the top of the image.
        let inside = pixel(36, 44);
        let outside = pixel(30, 20);
        assert!(
            inside[0] > 180 && inside[1] < 80,
            "expected a filled pixel at (36, 44), got {inside:?}"
        );
        assert!(
            outside[0] < 80,
            "expected background at (30, 20), got {outside:?}"
        );
    }
}
