struct Uniforms {
    center: vec3<f32>,
    scale: f32,
    right: vec3<f32>,
    _pad1: f32,
    up: vec3<f32>,
    _pad2: f32,
    viewport: vec2<f32>,
    _pad3: vec2<f32>,
};

@group(0) @binding(0) var<uniform> uniforms: Uniforms;

struct VertexInput {
    @location(0) position: vec3<f32>,
    @location(1) color: vec4<f32>,
};

struct VertexOutput {
    @builtin(position) clip_position: vec4<f32>,
    @location(0) color: vec4<f32>,
};

@vertex
fn vs_main(in: VertexInput) -> VertexOutput {
    let relative = in.position - uniforms.center;
    let camera = vec2<f32>(
        dot(relative, uniforms.right),
        dot(relative, uniforms.up),
    ) * uniforms.scale;
    // Clip space has +Y up. egui screen coordinates have +Y down, so the
    // flip lives only in `ViewBasis::world_to_screen`; doing it here as well
    // would mirror the mesh relative to picking and panning.
    let ndc = camera / (uniforms.viewport * 0.5);

    var out: VertexOutput;
    out.clip_position = vec4<f32>(ndc, 0.0, 1.0);
    out.color = in.color;
    return out;
}

@fragment
fn fs_main(in: VertexOutput) -> @location(0) vec4<f32> {
    return in.color;
}
