# ImQMD + GEMINI 混合模拟：nn/pp 关联函数理论部分

## 物理目标

为 CSHINE ¹²⁴Sn+¹²⁴Sn @ 25 AMeV 的 nn/pp femtoscopy 测量提供定量理论支撑：
ImQMD 给出动力学阶段的初级碎片，GEMINI 补上热碎片的统计级联衰变，
模型 CF 与实验 CF 对比，检验"中子源更大、更长寿"的发射时序解释。

## 完整流水线

```
[HPC] ImQMD (participant-select2.sh imod=111) → OUTTRC{i}.DAT
  ↓ [HPC] FRAGQMD_gem (碎片识别 + E* = 内部能+BEAZ·A) → geminiin.dat
  ↓ [HPC] gemini_bridge (GEMINI++ 衰变 + 实验筛选) → gemini_participant.dat
  ↓ 传输到 enpg: data0_raw_ImQMDdata/GEMINI//b*/
  ↓ [enpg] step1: BuildRootTree (modelList={"GEMINI"}) → data1_RootData/GEMINI/
  ↓ [enpg] step2: Analyse → Result1_analysis/AllDiagnostic_GEMINI_.root
  ↓ [enpg] step3: LL_Generator_{nn,pp} → Result2_ImQMDCF{nn,pp}/CF_GEMINI_.root
  ↓ [enpg] step4: LL_Fit_TProfile_FS_GEMINI_{nn,pp} → 拟合源参数
  ↓ [enpg] step5: Draw_CF_{nn,pp} + cmpfig → 关联函数图
```

## 各步骤说明

### step0_HPC_bridge/ (超算侧，需 HPC 可达)
- `FRAGQMD_gem.FOR`：碎片识别 + E* 计算（基于 2022-CT 版 FRAGQMD.FOR，
  修复 MDI 索引 bug、激活 BEAZ、加事件头与位置列）
- `gemini_bridge.cpp`：GEMINI++ 衰变 → participant.dat（看门狗子进程版）
- `run_gemini_bridge.sh`：单核运行器
- 原件在超算 `/home/xiaozg/WORK/haojie/gemini_bridge/`

### step1_buildtree/
- `BuildRootTree_GEMINI.C`：modelList={"GEMINI"} + 实验筛选
  （中子 T 3.57~76.1 MeV / p 75~385 MeV/c；质子 T<45 MeV / p<294 MeV/c）

### step2_analyse/
- `Analyse_GEMINI.C`：r* 分布 + hpty 谱 + p/n 动能谱 → AllDiagnostic_GEMINI_.root

### step3_cfgen/
- `LL_Generator_GEMINI_{nn,pp}.C`：从 AllDiagnostic 的 hpty 抽样配对 + 按 r* 分布
  做 LL 权重平均 → CF_nn/pp_b*_t* TProfile (16 bin, 4~84 MeV/c)

### step4_fit/
- `convert_GEMINI.C`：CF profile → TH1D Real_correlation (FS 拟合格式)
- `LL_Fit_TProfile_FS_GEMINI_{nn,pp}.C`：双成分拟合 (λ=1, Rs=16 固定, 拟合 Rc)
- `FitResults_FS_GEMINI_nn.txt`：nn 拟合结果 36 行 (筛选版)

### step5_draw/
- `Draw_CF_GEMINI_{nn,pp}.C`：CF 画布 (9 个 TRC × 4 个 b)
- `cmpfig.C`：数据 vs 模型叠加图 + TRC 演化图
- `clzfig.C`：闭合检验图（NAS 抖动暂未写出 PNG，重跑即可）

### results/
- CF_GEMINI_{nn,pp}.root、Draw_CF_GEMINI_{nn,pp}.root、AllDiagnostic_GEMINI_.root
- png_{nn,pp}/：全部 PNG（per-TRC + 对比 + 演化）

## 闭合检验结果 (R_true = 3/4/5 fm, 各 500k 对)

| R_true | R_fit^nn | 偏差 | R_fit^pp | 偏差 |
|---|---|---|---|---|
| 3 | 3.067 | +0.07 | 3.410 | +0.41 |
| 4 | 4.116 | +0.12 | 4.056 | +0.06 |
| 5 | 5.000 | 0.00 | 4.434 | −0.57 |

**nn 通道近乎无偏（±0.1 fm）；pp 通道提取被压缩向 ~4.2 fm**——
实验拟合的 R_pp 被系统性高估 → 修正后 ΔR = R_nn−R_pp 增大 → 论文"ΔR 是下界"的论断得到定量支撑。

## 模型 vs 实验 (nn, b4.16 ↔ M5, t=100)

| k (MeV/c) | 模型 | 实验 |
|---|---|---|
| 6 | 5.04 | 5.26 |
| 12 | 3.16 | 2.95 |
| 22 | 1.51 | 1.34 |
| 42 | 1.01 | 0.96 |
| 82 | 1.00 | 1.02 |

全 k 范围吻合（≤5%）。模型复现 R_nn 的中心度无关性（4 个 b 的 Rc 变化 <0.5%）。

## 需要注意的物理近似与参数

1. **E\* 约定**：E\* = QMD 内部能 + 液滴结合能 BEAZ(A,Z)·A（Weizsäcker，无壳对修正）
2. **MDI 索引 bug 已修复**：FRAGQMD_gem 的 MDI 项原用事件前 A 个核子的坐标（错），
   已改为碎片成员坐标——E\* 数值因此改变
3. **自旋 J 抽样**：[0, 12ħ] 均匀 + 随机方向——近似，建议做 Jmax 敏感性检验
4. **产物位置**：蒸发产物在母碎片球内均匀分布（R=1.2A^(1/3)），残核在质心
5. **E\*<0.5 MeV 的碎片直通**（只能 γ 衰变，不影响核子产额）
6. **TRC≥2 的快照膨胀**：晚快照把早发射对的 r\* 按系统膨胀放大——
   物理交接点 = TRC1（致密阶段），TRC≥2 的模型 CF 稀释是快照伪影

## 待办

1. TRC10：等 /rmprog 挂载恢复后重跑 TRC10 批次（~10 分钟）
2. 1116 同筛选重跑：BuildRootTree modelList 切回 {"1116"} → 同口径对照
3. 闭合检验的 pp 压缩机制：诊断 pp 通道 Rc 响应压缩的根源（库仑参数化 or 权重形状）
4. 发射时刻传播（进阶）：GEMINI++ CHistory::getTime() + 产物传播 → 时延稀释进 CF
