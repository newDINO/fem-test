# FEM Test — 2D 线弹性有限元原型

一个用于机械结构二维静力分析的实验性有限元软件原型。网格来自 Blender 等建模软件导出的 STL 平面薄片，也可以由外部程序用 `fem-types` 生成 `.fem` 项目。目前只支持**二维、小变形、线弹性、静力**分析，单元支持**三节点常应变三角形（Tri3 / CST）**与**六节点二次三角形（Tri6）**。

## 功能

- STL 平面网格导入：选择丢弃的坐标轴，自动焊接重复顶点、清理重复/退化三角形；非单个轴对齐平面面片会被拒绝并说明原因。导入结果为线性三角形，可在界面中一键升级为直边二次三角形（为每条边插入共享中点节点）。
- 二次三角形单元：支持 Tri6 网格的求解、线性/二次位移场、逐单元 6 个节点应力采样，以及 `.fem` 文件读写；网格校验会检查退化/翻转单元、共享边中点一致性，以及线性/二次非协调界面。
- `.fem` 项目文件读写（网格、材料库、截面、逐单元截面分配、边界条件、结果）。桌面版用系统文件对话框，Web 版通过浏览器上传/下载。
- 节点边界条件：逐节点、逐自由度（Ux、Uy）的位移约束（可非零）与集中力，支持框选后批量施加。
- 线性多点约束 `u_slave = u_master + offset`，用于周期性（RUC）边界；目前需通过 `.fem` 文件添加，GUI 只显示数量。
- 材料只描述本构：各向同性材料用 E、ν，也可以直接给出 3×3 刚度矩阵（各向异性，例如 RVE 均匀化结果）；截面引用材料并携带平面应力厚度，单元通过截面分配引用材料。平面应力 / 平面应变是全局设置。
- 结果可视化：变形网格（放大倍数可调）、von Mises 应力着色、约束与力标记；Tri6 单元细分为 4 个子三角形显示，应力按节点采样。
- 不做任何单位换算：E、几何、厚度、力需使用同一套一致单位。

## 快速开始

需要 Rust 1.95+（eframe 0.37 的要求）。

```bash
cargo run -p fem-gui
```

dev profile 已开启 O1 优化；需要更高性能时用 `--release`。

首次启动会加载内置的 `assets/plate.stl`（10×4 矩形板）。可以点“打开…”或按 `Ctrl/Cmd+O` 打开 `.fem` / `.stl`，也可以直接把文件拖进窗口；打开或拖入 STL 时会弹出导入对话框，用于选择丢弃轴、重新导入和查看导入统计；`Ctrl/Cmd+S` 保存为 `.fem`。左侧“网格”区可将当前 Tri3 网格升级为二次三角形（T6）。视口中左键点选节点（Shift/Ctrl 追加，拖拽框选），中键/右键平移，滚轮缩放，“适应视图”回到全图。

### Web 演示

```bash
rustup target add wasm32-unknown-unknown
cargo install wasm-pack
cargo install wasm-bindgen-cli   # 版本需与 Cargo.lock 中的 wasm-bindgen 一致
./crates/web/build.sh
python3 -m http.server 8000 --directory crates/web
# 打开 http://localhost:8000/
```

Web 版与桌面版共用 `fem-gui` 的界面代码，文件通过浏览器上传/下载，没有本地路径概念。渲染使用 wgpu：优先 WebGPU，回退 WebGL2；页面必须通过 HTTP(S) 打开（WebGPU 需要安全上下文），不能直接双击 `index.html`。

egui 内置字体不含中文字形：桌面版通过 `eframe` 的 `system_fonts` 按需加载系统中文字体，系统没有中文字体时会显示方框；Web 版由浏览器字体回退处理。

## 工程结构

```
crates/types/    # fem-types：数据契约（网格、材料、截面、结果、.fem 格式、网格校验）
crates/import/   # fem-import：STL 导入
crates/solver/   # fem-solver：Tri3/Tri6 单元核、高斯积分、组装、约束消元、求解
crates/gui/      # fem-gui：egui 界面与自定义 wgpu 视口（库 + 桌面二进制）
crates/web/      # fem-web：wasm 入口与构建脚本
assets/plate.stl # 内置示例网格
```

`fem-types` 只依赖 serde，不引入线性代数；`fem-import` 只依赖 `fem-types` 和 `stl_io`。`fem-solver` 通过 `pub use` 重新导出这些类型，`fem_solver::Mesh` 等旧路径仍然可用。

## STL 导入约束

STL 不保存拓扑，导入器会解析 ASCII / 二进制 STL，把选中的两个坐标投影到 XY，以“面内对角线 × 1e-6”为容差焊接顶点，并删除退化面和重复面。被丢弃轴上的跨度必须远小于面内尺寸，因此输入应由**平面薄片**导出，而不是封闭 3D 实体；实体请先在 Blender 中只保留要分析的面。

## 单位

界面和求解器不假设任何单位制。例如长度用 mm、E 用 MPa、力用 N，则应力结果为 MPa；换成 m / Pa / N 则结果以 Pa 计。平面应变忽略截面厚度。

## 项目文件格式

`fem-types` 是求解器与外部工具共用的数据契约，写网格生成器时只依赖它：

```toml
[dependencies]
fem-types = { path = "../fem-test/crates/types" }
```

```rust
use fem_types::{format, Material, Model, PlaneModel};

let model = Model::uniform(mesh, PlaneModel::PlaneStress, Material::default());
format::write_to_path("plate.fem", &format::File::from_model(model))?;
```

整个文件是一个 MessagePack map（`rmp-serde` 命名模式），顶层包含 `version` 字段和 `mesh` 等字段，可以直接用任意 MessagePack viewer 打开。map 可以只含 `mesh`，也可以是完整模型；完整模型的 `plane_model`、`materials`、`sections` 和 `element_sections` 必须同时存在。边界条件按“节点 + 分量”存储，不依赖求解器内部的 DOF 编号；周期约束以 `boundary.links` 保存，`offset` 显式存储，因此一个文件对应一个完整载荷工况。结果按单元保存一个或多个应力采样点（参考三角形局部坐标 + [σx, σy, τxy]），只保存原始量，von Mises、σz 等派生量在读取时重算。格式仍在早期阶段，当前版本号为 2，不保证旧文件兼容。

## 已知限制

- 仅 2D、Tri3/Tri6 三角形、小变形线弹性静力；视角固定为 XY 平面。
- 材料支持各向同性（E、ν）和直接给定 3×3 刚度矩阵的各向异性；GUI 只能编辑各向同性材料，各向异性材料目前需要外部 `.fem` 提供。GUI 可以编辑材料库和截面（材料引用 + 厚度），但还不能给单元指定截面（逐单元分配主要来自外部 `.fem`）。
- 周期约束需要外部程序生成 `.fem`；GUI 没有边界自动配对、宏观应变加载和均匀化后处理。
- Tri6 当前使用 3 点高斯积分（直边单元精确）；网格校验要求相邻二次单元共享同一个中点节点，并拒绝线性/二次单元共享边的非协调网格。
- 无网格生成、分布载荷、重力、接触和非线性。
- 打开 `.fem` 时校验网格拓扑，但结果只检查尺寸一致性，不重新求解。
- Web 版求解在主线程执行，大网格会短暂卡住页面；已下载的 `.fem` 不能重新读取，除非重新上传。
