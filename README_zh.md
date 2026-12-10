# CSHINEROOT

[English](README.md) | **中文版**

基于 **FairRoot v18.0.6** 构建的 **CSHINE / CSHINE+** 统一 Geant4 模拟、参数化数字化与 VME 实验数据解包框架。

## 目录结构

- `CshineData/`：`CshineStack`、`CshineMCTrack`、`CshineDetectorList`
- `passive/`：`CshineCave` 等被动体
- `geometry/`：`create_cshine_plus_geo.C`（生成 CSHINE+ `v2026_plus` 零重叠 TGeo 几何，含真空靶室）与 `media.geo`
- `gconfig/`：Geant4 VMC 配置（默认启用高精度低能中子库 `QGSP_BIC_HP`）
- `ssd/`：12 套 SSDT 望远镜（L1 Si + L2 DSSD + 3×3 CsI，置于真空靶室内）G4 模拟与参数化数字化
- `gamma/`：4×4 LYSO Gamma 电磁量能器 G4 模拟与参数化数字化
- `neutron/`：3×20（60 单元）塑闪中子阵列 G4 模拟（含步进级 Birks 淬灭）与参数化数字化
- `generators/`：`CshineImqmdGenerator`（读取 ImQMD+GEMINI 事件，支持 CM→Lab 洛伦兹变换、影响参数 `b` 传递与多核子离子注册）
- `imqmd_gemini/`：课题组 ImQMD + GEMINI 混合模拟源码与流水线脚本
- `unpack/`：2024 RIBLL1 VME 原始二进制流解包（`CshineVmeSource`、`CshineVmeMapping`、`CshineVmeRawHit`、`CshineAuxDigi`）
- `par/`：2024 真实 VME 865 通道映射表（`mapping_2024.txt`）
- `macro/`：运行与可视化宏（`run_single_test.C`, `export_vis.C`, `run_sim.C`, `run_digi.C`, `run_imqmd_sim.C`, `run_unpack_2024.C`, `make_sample_vme_bin.C`）

## 安装与快速开始

### 1. 克隆仓库并编译

```bash
git clone https://github.com/Haojie-thu/CSHINEROOT.git
cd CSHINEROOT

# 在 ENPG 服务器上可直接加载公共 FairSoft/FairRoot 环境；
# 在其他 Linux 机器上请先 export SIMPATH 和 FAIRROOTPATH
source ./env.sh

mkdir -p build && cd build
cmake ..
make -j8
cd ..

# 生成 CSHINE+ 探测器几何（自动零重叠检查）
root -l -b -q geometry/create_cshine_plus_geo.C
```

### 2. 单粒子快速测试与 VSCode 可视化

```bash
# 发射 20 个 50 MeV 质子指向 SSDT 望远镜
root -l -b -q 'macro/run_single_test.C(2212, 50.0, 36.0, -20.0, 20, 4.0, "build/single_test")'

# 导出 PNG 四宫格图、交互式 3D HTML 与含 FAIRGeom 几何的 ROOT 文件
root -l -b -q 'macro/export_vis.C("build/single_test/single_sim.root", "build/single_test/single_par.root", "build/single_test")'
```

在 VSCode Remote-SSH 中推荐直接预览：
- `build/single_test/cshine_layout_hits.png`：双击直接查看四宫格总览（XZ 俯视图、XY 正视图、SSD/Gamma 沉积能谱、中子 Birks 光产额谱）
- `build/single_test/cshine_vis_3d.html`：安装 `Live Preview` 扩展后右键 `Show Preview` 交互式旋转缩放
- `build/single_test/cshine_vis_summary.root`：使用 `ROOT File Viewer` 扩展展开 `FAIRGeom -> cave` 查看 3D 探测器构型

### 3. 全流程模拟、ImQMD+GEMINI 与 2024 VME 解包

```bash
# 混合粒子全阵列模拟 + 数字化
root -l -b -q 'macro/run_sim.C(100, "build/sim.root", "build/par.root")'
root -l -b -q 'macro/run_digi.C("build/sim.root", "build/par.root", "build/digi.root")'

# ImQMD + GEMINI 事件驱动模拟（默认 25 MeV/u 124Sn+124Sn CM->Lab 变换与全碎片输运）
root -l -b -q 'macro/run_imqmd_sim.C("input/sample_imqmd_gemini_4evt.dat", 4, "build/imqmd_sim.root", "build/imqmd_par.root", kFALSE, 25.0, 124.0, 124.0)'

# 2024 RIBLL1 VME 原始二进制流解包
root -l -b -q 'macro/make_sample_vme_bin.C("build/sample_2024.vme", 20)'
root -l -b -q 'macro/run_unpack_2024.C("build/sample_2024.vme", "par/mapping_2024.txt", "build/unpack.root", -1)'
```
