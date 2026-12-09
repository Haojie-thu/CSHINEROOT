# CSHINEROOT

基于 **FairRoot v18.0.6**（ENPG 服务器现成环境）构建的 **CSHINE / CSHINE+** 统一模拟与数据解包框架。

## 目录结构

- `CshineData/`：`CshineStack`、`CshineMCTrack`、`CshineDetectorList`
- `passive/`：`CshineCave` 等被动体
- `geometry/`：`create_cshine_plus_geo.C`（生成 CSHINE+ `v2026_plus` TGeo 几何）与 `media.geo`
- `gconfig/`：Geant4 VMC 配置（默认启用高精度低能中子物理列表 `QGSP_BIC_HP`）
- `ssd/`：12 套 SSDT 望远镜（L1 Si + L2 DSSD + 3×3 CsI）G4 模拟与参数化数字化
- `gamma/`：4×4 LYSO Gamma 电磁量能器 G4 模拟与参数化数字化
- `neutron/`：3×20（60 单元）塑闪中子阵列 G4 模拟（含步进级 Birks 淬灭）与参数化数字化
- `unpack/`：2024 RIBLL1 VME 原始二进制流解包（`CshineVmeSource` + `CshineVmeMapping` + `CshineVmeRawHit`），直接输出与模拟侧同构的 `Digi` 分支
- `par/`：通道映射参数表（`mapping_2024.txt`）
- `macro/`：运行宏（`run_sim.C`、`run_digi.C`、`run_unpack_2024.C`、`make_sample_vme_bin.C`）

## 快速开始（ENPG 服务器）

```bash
cd /nas/data/haojie/CSHINEROOT
source ./env.sh

# 1. 编译
mkdir -p build && cd build
cmake .. && make -j8
cd ..

# 2. 生成 CSHINE+ 几何（已自动做零重叠检查）
root -l -b -q geometry/create_cshine_plus_geo.C

# 3. 运行 Geant4 模拟（QGSP_BIC_HP）
root -l -b -q 'macro/run_sim.C(100, "build/sim.root", "build/par.root")'

# 4. 运行参数化数字化（能量分辨 + 光产额淬灭 + ToF 展宽）
root -l -b -q 'macro/run_digi.C("build/sim.root", "build/par.root", "build/digi.root")'

# 5. 运行 2024 VME 原始二进制解包
root -l -b -q 'macro/run_unpack_2024.C("/path/to/raw_vme.dat", "par/mapping_2024.txt", "build/unpack.root", -1)'
```
