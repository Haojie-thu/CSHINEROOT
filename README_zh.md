# CSHINEROOT

[English](README.md) | **中文版**

基于 **FairRoot v18.0.6** 构建的 **CSHINE / CSHINE+** 统一 Geant4 模拟、参数化数字化与 VME 实验数据解包框架。

## 目录结构

- `CshineData/`：`CshineStack`、`CshineMCTrack`、`CshineDetectorList`
- `passive/`：`CshineCave` 等被动体
- `geometry/`：`create_cshine_geo.C` / `create_cshine_plus_geo.C`（生成基于 2024 RIBLL1 真实实验基准外推的 `v2024` / `v2027` / `v2030_plus` 零重叠 TGeo 几何，含 1.5 m 大散射靶室）与 `media.geo`
- `gconfig/`：Geant4 VMC 配置（默认启用高精度低能中子库 `QGSP_BIC_HP`）
- `ssd/`：12 套 SSDT 望远镜（L1 Si + L2 DSSD + 3×3 CsI，置于真空靶室内）G4 模拟与参数化数字化
- `gamma/`：CsI(Tl) Gamma 电磁量能器（15/16 块 7×7×25 cm³）与 3 块塑闪反符合探测器的 G4 模拟与参数化数字化
- `neutron/`：3×20（60 单元）塑闪中子阵列 G4 模拟（含步进级 Birks 淬灭）与参数化数字化
- `t0multi/`：4 单元 BaF₂ `T0` 起始时间探测器（`R = 18 cm`）与前向 `2×(4×8)` 小 CsI(Tl) 多重度阵列（`CshineT0Multi`、`CshineT0MultiDigitizer`）
- `generators/`：`CshineImqmdGenerator`（读取 ImQMD+GEMINI 事件，支持 CM→Lab 洛伦兹变换、影响参数 `b` 传递与多核子离子注册）
- `imqmd_gemini/`：课题组 ImQMD + GEMINI 混合模拟源码与流水线脚本
- `unpack/`：2024 RIBLL1 VME 原始二进制流解包（`CshineVmeSource`、`CshineVmeMapping`、`CshineVmeRawHit`、`CshineAuxDigi`）
- `cal/`：解耦的 VME 刻度任务（`CshineVmeCalTask`：`CshineVmeRawHit` → 刻度后的 `E/T` 探测器 Digi）
- `reco/`：统一物理重建库（`CshineRecoTask`、`CshineRecoTrack`、`CshineRecoNeutron`、`CshineRecoGamma`、`CshineEventSummary`），MC 与实验数据共用同一接口
- `par/`：2024 真实 VME 865 通道映射表（`mapping_2024.txt`）与数字化参数文件（`digi_default.par`）
- `test/`：`CTest` 回归测试套件（`test/run_ctest.sh`，运行 `cd build && ctest --output-on-failure`）
- `macro/`：模拟、数字化、解包、刻度、重建、分析与可视化宏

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

### 2. 可视化指南（单粒子发射与 3D 查看）

可通过以下两种方式查看组装后的全谱仪几何（真空靶室、12 套 SSDT、CsI(Tl) Gamma 电磁量能器与 3 块反符合探测器、60 单元中子阵列）以及模拟径迹与击中点：

#### 方式 A：VSCode Remote-SSH 直接预览（无需 X11 / OpenGL）

使用 `run_single_test.C(pdg, Ek_MeV, thetaDeg, phiDeg, nEvents, spreadDeg, outDir)` 发射任意粒子（默认保存径迹），再导出可视化文件：

```bash
# 示例 1：发射 20 个 50 MeV 质子指向 SSDT 望远镜
root -l -b -q 'macro/run_single_test.C(2212, 50.0, 30.0, -22.0, 20, 2.5, "build/single_test")'

# 示例 2：发射 30 个 25 MeV 中子指向中子墙 0（R ~ 221 cm）
# root -l -b -q 'macro/run_single_test.C(2112, 25.0, 40.0, 173.0, 30, 2.0, "build/single_test")'

# 示例 3：发射 20 个 20 MeV γ 光子指向 CsI(Tl) Gamma 量能器与反符合探测器（R = 115 cm, az = +110 deg）
# root -l -b -q 'macro/run_single_test.C(22, 20.0, 110.0, 0.0, 20, 2.0, "build/single_test")'

# 导出 PNG 四宫格图、交互式 3D HTML 与含 FAIRGeom 几何的 ROOT 文件
root -l -b -q 'macro/export_vis.C("build/single_test/single_sim.root", "build/single_test/single_par.root", "build/single_test")'
```

在 VSCode Remote-SSH 中推荐直接预览：
- `build/single_test/cshine_vis_3d.html`：交互式 3D 旋转缩放视图，包含真空靶室、探测器、径迹、击中点与图层开关（安装 `Live Preview` 扩展后右键 `Show Preview`）
- `build/single_test/cshine_vis_summary.root`：使用 `ROOT File Viewer` 扩展展开 `FAIRGeom -> cave` 查看完整 3D `TGeoManager` 探测器构型
- `build/single_test/cshine_layout_hits.png`：双击直接查看四宫格总览（含真空靶室轮廓的 XZ 俯视图、XY 正视图、SSD/Gamma 沉积能谱、中子 Birks 光产额谱）

#### 方式 B：ROOT 交互式 3D 事件显示（`FairEventManager` / TEve）

若通过 X11 转发登录（`ssh -Y enpg`）或在本地 Linux 桌面运行，可直接打开 FairRoot 交互式 3D OpenGL 事件显示窗口，逐事件浏览径迹与各探测器击中点：

```bash
root -l 'macro/eventDisplay.C("build/single_test/single_sim.root", "build/single_test/single_par.root")'
```

*（注：`run_single_test.C` 默认开启 `SetStoreTraj(kTRUE)`；如需查看 `run_sim.C` 或 `run_imqmd_sim.C` 的径迹，可在对应宏中临时将 `SetStoreTraj` 设为 `kTRUE`。）*

### 3. 全流程模拟、ImQMD+GEMINI 与 2024 VME 解包

```bash
# 混合粒子全阵列模拟 + 数字化
root -l -b -q 'macro/run_sim.C(100, "build/sim.root", "build/par.root")'
root -l -b -q 'macro/run_digi.C("build/sim.root", "build/par.root", "build/digi.root")'

# ImQMD + GEMINI 完整 MC 流水线（模拟 -> 数字化 -> 重建 -> 分析）
root -l -b -q 'macro/run_imqmd_sim.C("input/sample_imqmd_gemini_4evt.dat", 4, "build/imqmd_sim.root", "build/imqmd_par.root")'
root -l -b -q 'macro/run_digi.C("build/imqmd_sim.root", "build/imqmd_par.root", "build/imqmd_digi.root")'
root -l -b -q 'macro/run_reco.C("build/imqmd_digi.root", "build/imqmd_reco.root")'
root -l -b -q 'macro/run_analysis_np.C("build/imqmd_reco.root", "build/analysis_np.root")'

# 解耦的 2024 RIBLL1 VME 实验数据流水线（二进制 -> RawHit -> 刻度 E/T -> 重建）
root -l -b -q 'macro/make_sample_vme_bin.C("build/sample_2024.vme", 20)'
root -l -b -q 'macro/run_cal_2024.C("build/sample_2024.vme", "par/mapping_2024.txt", "build/cal_2024.root", -1)'
root -l -b -q 'macro/run_reco.C("build/cal_2024.root", "build/data_reco.root")'

# 运行自动化 CTest 回归测试套件
cd build && ctest --output-on-failure && cd ..
```
