use std::borrow::Cow;
use std::collections::{BTreeMap, BTreeSet};
use std::sync::Arc;

use bytemuck::{Pod, Zeroable};
use eframe::egui;
use eframe::egui_wgpu::{self, wgpu};
use fem_solver::{
    BoundaryConditions, DofMap, Element, Mesh, NodeId, SolveResult, TET_EDGES, TET_FACES,
    signed_volume6,
};

use crate::camera::ViewBasis;

#[repr(C)]
#[derive(Clone, Copy, Debug, Pod, Zeroable)]
pub struct Vertex {
    pub position: [f32; 3],
    pub color: [f32; 4],
}

#[derive(Clone, Debug, Default)]
pub struct RenderData {
    pub fill: Vec<Vertex>,
    pub lines: Vec<Vertex>,
}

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

fn dot3(a: [f64; 3], b: [f64; 3]) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

fn sub3(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}

fn cross3(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}

fn normalize3(v: [f64; 3]) -> [f64; 3] {
    let len = dot3(v, v).sqrt();
    if len <= 1e-30 {
        [1.0, 0.0, 0.0]
    } else {
        [v[0] / len, v[1] / len, v[2] / len]
    }
}

fn push_vertex(out: &mut Vec<Vertex>, p: [f64; 3], color: [f32; 4]) {
    out.push(Vertex {
        position: [p[0] as f32, p[1] as f32, p[2] as f32],
        color,
    });
}

fn push_line(out: &mut Vec<Vertex>, a: [f64; 3], b: [f64; 3], color: [f32; 4]) {
    push_vertex(out, a, color);
    push_vertex(out, b, color);
}

#[derive(Clone, Copy)]
struct Triangle {
    positions: [[f64; 3]; 3],
    colors: [[f32; 4]; 3],
    depth: f64,
}

fn push_triangle(
    triangles: &mut Vec<Triangle>,
    p0: [f64; 3],
    p1: [f64; 3],
    p2: [f64; 3],
    c0: [f32; 4],
    c1: [f32; 4],
    c2: [f32; 4],
    view: &ViewBasis,
) {
    let centroid = [
        (p0[0] + p1[0] + p2[0]) / 3.0,
        (p0[1] + p1[1] + p2[1]) / 3.0,
        (p0[2] + p1[2] + p2[2]) / 3.0,
    ];
    let depth = dot3(sub3(centroid, view.target), view.eye);
    triangles.push(Triangle {
        positions: [p0, p1, p2],
        colors: [c0, c1, c2],
        depth,
    });
}

fn stress_color(t: f32) -> [f32; 4] {
    let t = t.clamp(0.0, 1.0);
    // blue -> cyan -> green -> yellow -> red
    let (r, g, b) = if t < 0.25 {
        let s = t / 0.25;
        (0.0, s, 1.0)
    } else if t < 0.5 {
        let s = (t - 0.25) / 0.25;
        (0.0, 1.0, 1.0 - s)
    } else if t < 0.75 {
        let s = (t - 0.5) / 0.25;
        (s, 1.0, 0.0)
    } else {
        let s = (t - 0.75) / 0.25;
        (1.0, 1.0 - s, 0.0)
    };
    [r, g, b, 1.0]
}

fn shaded(color: [f32; 4], p0: [f64; 3], p1: [f64; 3], p2: [f64; 3], eye: [f64; 3]) -> [f32; 4] {
    let normal = normalize3(cross3(sub3(p1, p0), sub3(p2, p0)));
    let light = normalize3([
        0.35 + eye[0] * 0.2,
        -0.45 + eye[1] * 0.2,
        0.82 + eye[2] * 0.2,
    ]);
    let brightness = (0.72 + 0.28 * dot3(normal, light).abs()) as f32;
    [
        color[0] * brightness,
        color[1] * brightness,
        color[2] * brightness,
        color[3],
    ]
}

#[derive(Clone, Copy)]
struct SurfaceFace {
    /// Corners in slots 0..3; for quadratic faces slots 3..6 are the midside
    /// nodes on edges `(0-1, 1-2, 2-0)` respectively.
    nodes: [NodeId; 6],
    /// Corresponding element-local node indices, used to look up nodal stress
    /// samples for quadratic faces.
    local_nodes: [usize; 6],
    quadratic: bool,
    element_index: usize,
}

fn edge_midside_local_index(a: usize, b: usize) -> Option<usize> {
    TET_EDGES
        .iter()
        .position(|edge| (edge[0] == a && edge[1] == b) || (edge[0] == b && edge[1] == a))
        .map(|edge_index| 4 + edge_index)
}

/// Boundary triangular faces of a tetrahedral mesh (Tet4 or Tet10), with the
/// owning element index. Faces are oriented outward using the signed tet
/// volume and deduplicated by their corner nodes.
fn boundary_surface_faces(mesh: &Mesh) -> Vec<SurfaceFace> {
    let mut faces: BTreeMap<[u32; 3], (usize, SurfaceFace)> = BTreeMap::new();

    for (element_index, element) in mesh.elements.iter().enumerate() {
        let (corner_nodes, quadratic, nodes10) = match *element {
            Element::Tet4(tet) => (tet, false, None),
            Element::Tet10(tet) => ([tet[0], tet[1], tet[2], tet[3]], true, Some(tet)),
            _ => continue,
        };
        let coords = corner_nodes.map(|id| mesh.node_position(id));
        let positive = signed_volume6(coords[0], coords[1], coords[2], coords[3]) >= 0.0;

        for template in TET_FACES {
            let mut corner_indices = template;
            if !positive {
                corner_indices.swap(1, 2);
            }
            let [a, b, c] = corner_indices;
            let corners = [corner_nodes[a], corner_nodes[b], corner_nodes[c]];
            let mut face = SurfaceFace {
                nodes: [
                    corners[0], corners[1], corners[2], corners[0], corners[0], corners[0],
                ],
                local_nodes: [a, b, c, a, a, a],
                quadratic,
                element_index,
            };
            if quadratic {
                let Some(tet10) = nodes10 else {
                    continue;
                };
                for (slot, (first, second)) in [(3, (a, b)), (4, (b, c)), (5, (c, a))] {
                    let Some(local) = edge_midside_local_index(first, second) else {
                        continue;
                    };
                    face.nodes[slot] = tet10[local];
                    face.local_nodes[slot] = local;
                }
            }
            let mut key = [corners[0].0, corners[1].0, corners[2].0];
            key.sort_unstable();
            if let Some(entry) = faces.get_mut(&key) {
                entry.0 += 1;
            } else {
                faces.insert(key, (1, face));
            }
        }
    }

    faces
        .into_values()
        .filter(|(count, _)| *count == 1)
        .map(|(_, face)| face)
        .collect()
}

#[derive(Clone, Copy, Debug)]
pub struct RenderOptions {
    pub show_edges: bool,
    pub show_nodes: bool,
    pub show_constraints: bool,
    pub show_forces: bool,
    pub show_stress: bool,
    pub show_deformed: bool,
    pub deformation_scale: f64,
}

impl Default for RenderOptions {
    fn default() -> Self {
        Self {
            show_edges: true,
            show_nodes: true,
            show_constraints: true,
            show_forces: true,
            show_stress: true,
            show_deformed: true,
            deformation_scale: 1.0,
        }
    }
}

pub fn build_render_data(
    mesh: Option<&Mesh>,
    result: Option<&SolveResult>,
    bc: &BoundaryConditions,
    selected: &BTreeSet<NodeId>,
    options: RenderOptions,
    view: &ViewBasis,
) -> RenderData {
    let Some(mesh) = mesh else {
        return RenderData::default();
    };
    let Some(bounds) = mesh.bounds() else {
        return RenderData::default();
    };

    let diag = bounds.diagonal().max(1e-12);
    let marker = diag * 0.004;
    let mut out = RenderData::default();

    let position = |node: NodeId| -> [f64; 3] {
        let mut base = mesh.node_position(node);
        if options.show_deformed
            && let Some(result) = result
        {
            for component in 0..result.dofs_per_node.min(3) {
                base[component] += options.deformation_scale * result.displacement(node, component);
            }
        }
        base
    };

    let stress_bounds = if options.show_stress {
        result.and_then(|result| {
            let mut min = f64::INFINITY;
            let mut max = f64::NEG_INFINITY;
            for element in &result.stresses {
                for sample in &element.samples {
                    min = min.min(sample.von_mises);
                    max = max.max(sample.von_mises);
                }
            }
            (min.is_finite() && max.is_finite()).then_some((min, max))
        })
    } else {
        None
    };

    let default_color = [0.70, 0.77, 0.84, 1.0];
    let color_for_vm = |vm: f64| -> [f32; 4] {
        let Some((min, max)) = stress_bounds else {
            return default_color;
        };
        let range = max - min;
        // With a uniform stress field there is no meaningful scale;
        // use the middle color instead of dumping everything to blue.
        let t = if range <= 1e-12 * max.abs().max(1.0) {
            0.5
        } else {
            ((vm - min) / range) as f32
        };
        stress_color(t)
    };

    let mut triangles: Vec<Triangle> = Vec::new();

    for (element_index, element) in mesh.elements.iter().enumerate() {
        let samples = result
            .and_then(|result| result.stresses.get(element_index))
            .map(|stress| stress.samples.as_slice());

        match element {
            Element::Tri3(nodes) => {
                let color = samples
                    .and_then(|samples| samples.first())
                    .map_or(default_color, |sample| color_for_vm(sample.von_mises));
                push_triangle(
                    &mut triangles,
                    position(nodes[0]),
                    position(nodes[1]),
                    position(nodes[2]),
                    color,
                    color,
                    color,
                    view,
                );
            }
            Element::Tri6(nodes) => {
                // Color each sub-triangle by the stress at its local nodes.
                // If a result does not carry six nodal samples, fall back to
                // a single constant color for the whole element.
                let sample_color = |local_index: usize| -> [f32; 4] {
                    match samples {
                        Some(samples) if samples.len() == 6 => {
                            color_for_vm(samples[local_index].von_mises)
                        }
                        Some(samples) if !samples.is_empty() => color_for_vm(samples[0].von_mises),
                        _ => default_color,
                    }
                };
                const SUBDIVISIONS: [[usize; 3]; 4] = [[0, 3, 5], [3, 1, 4], [5, 4, 2], [3, 4, 5]];
                for sub in SUBDIVISIONS {
                    let p = [
                        position(nodes[sub[0]]),
                        position(nodes[sub[1]]),
                        position(nodes[sub[2]]),
                    ];
                    push_triangle(
                        &mut triangles,
                        p[0],
                        p[1],
                        p[2],
                        sample_color(sub[0]),
                        sample_color(sub[1]),
                        sample_color(sub[2]),
                        view,
                    );
                }
            }
            Element::Tet4(_) | Element::Tet10(_) => {}
        }
    }

    let boundary_faces = boundary_surface_faces(mesh);
    for face in &boundary_faces {
        let samples = result
            .and_then(|result| result.stresses.get(face.element_index))
            .map(|stress| stress.samples.as_slice());
        if face.quadratic {
            let sample_color = |local_index: usize| -> [f32; 4] {
                match samples {
                    Some(samples) if samples.len() == 10 => {
                        color_for_vm(samples[local_index].von_mises)
                    }
                    Some(samples) if !samples.is_empty() => color_for_vm(samples[0].von_mises),
                    _ => default_color,
                }
            };
            const SUBDIVISIONS: [[usize; 3]; 4] = [[0, 3, 5], [3, 1, 4], [5, 4, 2], [3, 4, 5]];
            for sub in SUBDIVISIONS {
                let p = [
                    position(face.nodes[sub[0]]),
                    position(face.nodes[sub[1]]),
                    position(face.nodes[sub[2]]),
                ];
                let colors = [
                    shaded(
                        sample_color(face.local_nodes[sub[0]]),
                        p[0],
                        p[1],
                        p[2],
                        view.eye,
                    ),
                    shaded(
                        sample_color(face.local_nodes[sub[1]]),
                        p[0],
                        p[1],
                        p[2],
                        view.eye,
                    ),
                    shaded(
                        sample_color(face.local_nodes[sub[2]]),
                        p[0],
                        p[1],
                        p[2],
                        view.eye,
                    ),
                ];
                push_triangle(
                    &mut triangles,
                    p[0],
                    p[1],
                    p[2],
                    colors[0],
                    colors[1],
                    colors[2],
                    view,
                );
            }
        } else {
            let color = samples
                .and_then(|samples| samples.first())
                .map_or(default_color, |sample| color_for_vm(sample.von_mises));
            let p = [
                position(face.nodes[0]),
                position(face.nodes[1]),
                position(face.nodes[2]),
            ];
            let lit = shaded(color, p[0], p[1], p[2], view.eye);
            push_triangle(&mut triangles, p[0], p[1], p[2], lit, lit, lit, view);
        }
    }

    // Painter's algorithm: draw far triangles first. The render pass is
    // shared with egui and has no depth attachment, which is sufficient for
    // the linear elements currently supported.
    triangles.sort_by(|a, b| a.depth.total_cmp(&b.depth));
    for triangle in triangles {
        for (position, color) in triangle.positions.iter().zip(triangle.colors) {
            push_vertex(&mut out.fill, *position, color);
        }
    }

    let is_3d = !boundary_faces.is_empty();
    let edge_color = [0.10, 0.14, 0.18, 0.9];
    if options.show_edges {
        if is_3d {
            let mut edges = BTreeSet::new();
            let mut insert = |a: NodeId, b: NodeId| {
                edges.insert((a.0.min(b.0), a.0.max(b.0)));
            };
            for face in &boundary_faces {
                if face.quadratic {
                    for (a, b) in [(0, 3), (3, 1), (1, 4), (4, 2), (2, 5), (5, 0)] {
                        insert(face.nodes[a], face.nodes[b]);
                    }
                } else {
                    for i in 0..3 {
                        insert(face.nodes[i], face.nodes[(i + 1) % 3]);
                    }
                }
            }
            for (a, b) in edges {
                let (a, b) = (NodeId(a), NodeId(b));
                push_line(&mut out.lines, position(a), position(b), edge_color);
            }
        } else {
            for edge in mesh.edges() {
                push_line(
                    &mut out.lines,
                    position(edge[0]),
                    position(edge[1]),
                    edge_color,
                );
            }
        }
    }

    // Node markers. They stay at the undeformed positions so that picking and
    // the original geometry remain stable while the filled shape deforms.
    if options.show_nodes || !selected.is_empty() {
        let axes = if is_3d { 3 } else { 2 };
        for (index, node) in mesh.nodes.iter().enumerate() {
            let base = node.position;
            let node_id = NodeId(index as u32);
            let is_selected = selected.contains(&node_id);
            if !options.show_nodes && !is_selected {
                continue;
            }
            let color = if is_selected {
                [1.0, 0.86, 0.05, 1.0]
            } else {
                [0.20, 0.27, 0.34, 0.65]
            };
            let r = if is_selected { marker * 2.5 } else { marker };
            for axis in 0..axes {
                let mut a = base;
                let mut b = base;
                a[axis] -= r;
                b[axis] += r;
                push_line(&mut out.lines, a, b, color);
            }
        }
    }

    let dofs_per_node = mesh.elements.first().map(Element::dimension).unwrap_or(2);
    let dof_map = DofMap::new(mesh.nodes.len(), dofs_per_node);

    if options.show_constraints {
        let mut constrained_nodes = BTreeSet::new();
        for dof in bc.prescribed.keys() {
            constrained_nodes.insert(dof_map.node_of(*dof));
        }
        for node in constrained_nodes {
            let p = mesh.node_position(node);
            let r = marker * 2.0;
            let color = [0.98, 0.48, 0.08, 1.0];
            if is_3d {
                for axis in 0..3 {
                    let mut a = p;
                    let mut b = p;
                    a[axis] -= r;
                    b[axis] += r;
                    push_line(&mut out.lines, a, b, color);
                }
            } else {
                let a = [p[0] - r, p[1], p[2]];
                let b = [p[0], p[1] + r, p[2]];
                let c = [p[0] + r, p[1], p[2]];
                let d = [p[0], p[1] - r, p[2]];
                push_line(&mut out.lines, a, b, color);
                push_line(&mut out.lines, b, c, color);
                push_line(&mut out.lines, c, d, color);
                push_line(&mut out.lines, d, a, color);
            }
        }
    }

    // Force arrows: sum the DOF components at each node.
    if options.show_forces {
        let mut nodal_forces: BTreeMap<NodeId, [f64; 3]> = BTreeMap::new();
        for (&dof, &value) in &bc.forces {
            let component = dof_map.component_of(dof);
            if component < dofs_per_node {
                nodal_forces.entry(dof_map.node_of(dof)).or_insert([0.0; 3])[component] += value;
            }
        }
        let magnitude = |f: [f64; 3]| (f[0] * f[0] + f[1] * f[1] + f[2] * f[2]).sqrt();
        let max_force = nodal_forces
            .values()
            .map(|v| magnitude(*v))
            .fold(0.0_f64, f64::max);
        for (node, force) in nodal_forces {
            let force_magnitude = magnitude(force);
            if force_magnitude <= 1e-30 || max_force <= 0.0 {
                continue;
            }
            let p = mesh.node_position(node);
            let dir = [
                force[0] / force_magnitude,
                force[1] / force_magnitude,
                force[2] / force_magnitude,
            ];
            let length = (diag * 0.14 * force_magnitude / max_force).max(marker * 2.0);
            let tip = [
                p[0] + dir[0] * length,
                p[1] + dir[1] * length,
                p[2] + dir[2] * length,
            ];
            let color = [0.92, 0.16, 0.10, 1.0];
            push_line(&mut out.lines, p, tip, color);

            let head = (length * 0.25).clamp(marker * 1.5, length * 0.45);
            let reference = if dir[2].abs() < 0.9 {
                [0.0, 0.0, 1.0]
            } else {
                [1.0, 0.0, 0.0]
            };
            let side = normalize3(cross3(dir, reference));
            let base = [
                tip[0] - dir[0] * head,
                tip[1] - dir[1] * head,
                tip[2] - dir[2] * head,
            ];
            for sign in [-1.0, 1.0] {
                let offset = head * 0.45 * sign;
                push_line(
                    &mut out.lines,
                    tip,
                    [
                        base[0] + side[0] * offset,
                        base[1] + side[1] * offset,
                        base[2] + side[2] * offset,
                    ],
                    color,
                );
            }
        }
    }

    out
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

    use super::*;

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

    #[test]
    fn tet4_box_renders_only_its_boundary_faces() {
        let mesh = fem_meshgen::structured_box_tet4(1, 1, 1, [1.0, 1.0, 1.0]);
        let view = crate::camera::Camera::orbital().basis();
        let data = build_render_data(
            Some(&mesh),
            None,
            &BoundaryConditions::default(),
            &BTreeSet::new(),
            RenderOptions::default(),
            &view,
        );
        // A cube has 6 quad faces = 12 triangles on its boundary, independent
        // of how many tetrahedra it was split into.
        assert_eq!(data.fill.len(), 12 * 3);
        assert!(!data.lines.is_empty());
        assert_eq!(boundary_surface_faces(&mesh).len(), 12);

        let quadratic = mesh.promote_to_tet10().unwrap();
        let quadratic_data = build_render_data(
            Some(&quadratic),
            None,
            &BoundaryConditions::default(),
            &BTreeSet::new(),
            RenderOptions::default(),
            &view,
        );
        assert_eq!(boundary_surface_faces(&quadratic).len(), 12);
        assert_eq!(quadratic_data.fill.len(), 12 * 4 * 3);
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
