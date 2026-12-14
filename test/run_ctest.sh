#!/bin/bash
# CTest runner for CSHINEROOT regression tests.
set -euo pipefail

SRC_DIR="$1"
TEST_NAME="$2"
cd "${SRC_DIR}"
source ./env.sh > /dev/null

mkdir -p build/ctest

case "${TEST_NAME}" in
  geometry_all_eras)
    OUT=$(root -l -b -q 'geometry/create_cshine_geo.C("v2024")' \
          && root -l -b -q 'geometry/create_cshine_geo.C("v2027")' \
          && root -l -b -q geometry/create_cshine_plus_geo.C)
    echo "${OUT}"
    if echo "${OUT}" | grep -E "Number of illegal overlaps/extrusions : [1-9]"; then
      echo "[FAIL] Geometry overlap detected!"
      exit 1
    fi
    ;;
  single_sim_vis)
    root -l -b -q 'macro/run_single_test.C(2212, 50.0, 36.0, -20.0, 5, 3.0, "build/ctest/single")'
    # Verify zero cross-subsystem overlaps in the combined FAIRGeom assembly
    OVL_OUT=$(root -l -b -q -e 'TFile* f = TFile::Open("build/ctest/single/single_par.root"); FairGeoParSet* p = (FairGeoParSet*)f->Get("FairGeoParSet"); TGeoManager* g = p ? p->GetGeometry() : (TGeoManager*)f->Get("FAIRGeom"); if (!g) { std::cerr << "NO_GEOM\n"; gSystem->Exit(1); } g->CheckOverlaps(0.001); g->PrintOverlaps();')
    echo "${OVL_OUT}"
    if echo "${OVL_OUT}" | grep -E "Number of illegal overlaps/extrusions : [1-9]"; then
      echo "[FAIL] Full-assembly FAIRGeom overlap detected!"
      exit 1
    fi
    root -l -b -q 'macro/export_vis.C("build/ctest/single/single_sim.root", "build/ctest/single/single_par.root", "build/ctest/single")'
    test -s build/ctest/single/cshine_vis_3d.html
    test -s build/ctest/single/cshine_layout_hits.png
    test -s build/ctest/single/cshine_vis_summary.root
    ;;
  imqmd_full_pipeline)
    root -l -b -q 'macro/run_imqmd_sim.C("input/sample_imqmd_gemini_4evt.dat", 4, "build/ctest/imqmd_sim.root", "build/ctest/imqmd_par.root")'
    root -l -b -q 'macro/run_digi.C("build/ctest/imqmd_sim.root", "build/ctest/imqmd_par.root", "build/ctest/imqmd_digi.root")'
    root -l -b -q 'macro/run_reco.C("build/ctest/imqmd_digi.root", "build/ctest/imqmd_reco.root")'
    root -l -b -q 'macro/run_analysis_np.C("build/ctest/imqmd_reco.root", "build/ctest/analysis_np.root")'
    test -s build/ctest/analysis_np.root
    ;;
  vme_unpack_cal_reco)
    root -l -b -q 'macro/make_sample_vme_bin.C("build/ctest/sample_2024.vme", 20)'
    root -l -b -q 'macro/run_cal_2024.C("build/ctest/sample_2024.vme", "par/mapping_2024.txt", "build/ctest/cal_2024.root", -1)'
    root -l -b -q 'macro/run_reco.C("build/ctest/cal_2024.root", "build/ctest/data_reco.root")'
    test -s build/ctest/data_reco.root
    ;;
  *)
    echo "[ERROR] Unknown test name: ${TEST_NAME}"
    exit 1
    ;;
esac
