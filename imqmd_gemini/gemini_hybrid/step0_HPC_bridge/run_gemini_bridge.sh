#!/bin/bash
# ============================================================
# run_gemini_bridge.sh — GEMINI 二次衰变单核运行器
#
# 用法: run_gemini_bridge.sh <c运行目录> <TRC编号> [Emin_MeV=0.5] [Jmax=12]
#   例: run_gemini_bridge.sh /home/xiaozg/WORK/haojie/E25/b4.16/c1 1
#
# 流程:
#   OUTTRC{i}.DAT (ImQMD末态, 2022-CT QMD-R 输出)
#     -> FRAGQMD_gem (碎片识别 + E*=内部能+液滴结合能 + geminiin.dat v2)
#     -> gemini_bridge (GEMINI++ 级联衰变)
#     -> gemini_participant.dat (与 participant.dat 同格式, 可直接进 BuildRootTree)
#
# 前提: <c运行目录> 内有 OUTTRC{i}.DAT 和 INPUT.DAT
#       (PARA/SKYPARA/MASS.DAT 及其余表文件由本脚本自动补齐)
# ============================================================
GB=/home/xiaozg/WORK/haojie/gemini_bridge
rundir=$1
TRC=${2:-1}
Emin=${3:-0.5}
Jmax=${4:-12}

if [ -z "$rundir" ] || [ ! -d "$rundir" ]; then
    echo "用法: $0 <c运行目录> <TRC编号> [Emin] [Jmax]"; exit 1
fi
if [ ! -f "$rundir/OUTTRC${TRC}.DAT" ]; then
    echo "错误: $rundir/OUTTRC${TRC}.DAT 不存在"; exit 1
fi

cd "$rundir" || exit 1

# 程序与表文件(缺则补)
cp $GB/FRAGQMD_gem $GB/gemini_bridge . 2>/dev/null
for t in MC-DIS.DAT PN-EKIN.DAT NCOL_PRO.DAT mass_mas03_table.txt PARA.DAT SKYPARA.DAT MASS.DAT; do
    [ -f "$t" ] || cp $GB/tbl_extra/$t .
done
[ -f INPUT.DAT ] || cp $GB/tbl_extra/INPUT.DAT .

# 1) 碎片识别 + 激发能 + geminiin.dat (读 QMDRP.DAT)
cp OUTTRC${TRC}.DAT QMDRP.DAT
./FRAGQMD_gem > FRAGQMD_gem.log 2>&1

# 2) GEMINI++ 二次衰变 -> participant 格式
./gemini_bridge geminiin.dat gemini_participant.dat $Emin $Jmax 0 > gemini_bridge.log 2>&1

echo "done: $(pwd)/gemini_participant.dat ($(wc -l < gemini_participant.dat) lines)"
