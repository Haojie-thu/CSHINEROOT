# CSHINEROOT

**English** | [中文版](README_zh.md)

Unified Geant4 simulation, parameterized digitization, and VME raw-data unpacking framework for **CSHINE / CSHINE+**, built on **FairRoot v18.0.6**.

## Directory Structure

- `CshineData/`: Core MC data structures (`CshineStack`, `CshineMCTrack`, `CshineDetectorList`)
- `passive/`: Passive volumes (`CshineCave`, etc.)
- `geometry/`: `create_cshine_geo.C` / `create_cshine_plus_geo.C` (versioned `v2024`, `v2027`, `v2030_plus` overlap-free TGeo geometries anchored to the published 2024 RIBLL1 setup, including the 1.5 m LSC vacuum chamber) and `media.geo`
- `gconfig/`: Geant4 VMC configuration (`QGSP_BIC_HP` enabled by default for high-precision low-energy neutron transport)
- `ssd/`: 12 SSDT telescopes (L1 Si + L2 DSSD + 3×3 CsI, enclosed in the vacuum target chamber) Geant4 simulation and parameterized digitizer
- `gamma/`: CsI(Tl) Gamma electromagnetic calorimeter (15/16 × 7×7×25 cm³) + 3 plastic-scintillator anti-coincidence veto paddles Geant4 simulation and parameterized digitizer
- `neutron/`: 3×20 (60-unit) plastic-scintillator neutron array Geant4 simulation (with step-level Birks quenching) and parameterized digitizer
- `t0multi/`: 4 BaF₂ `T0` start-time counters (`R = 18 cm`) + forward `2×(4×8)` small CsI(Tl) `Multiplicity` array (`CshineT0Multi`, `CshineT0MultiDigitizer`)
- `generators/`: `CshineImqmdGenerator` (reads ImQMD+GEMINI events with CM→Lab Lorentz boost, impact parameter `b` propagation, and automatic ion registration)
- `imqmd_gemini/`: Group ImQMD + GEMINI hybrid simulation sources and analysis pipeline scripts
- `unpack/`: 2024 RIBLL1 VME raw binary unpacker (`CshineVmeSource`, `CshineVmeMapping`, `CshineVmeRawHit`, `CshineAuxDigi`)
- `cal/`: Decoupled VME calibration task (`CshineVmeCalTask`: `CshineVmeRawHit` → calibrated `E/T` detector Digis)
- `reco/`: Unified downstream reconstruction (`CshineRecoTask`, `CshineRecoTrack`, `CshineRecoNeutron`, `CshineRecoGamma`, `CshineEventSummary`) shared by MC and calibrated data
- `par/`: Authoritative 2024 865-channel VME mapping (`mapping_2024.txt`) and centralized digitizer parameters (`digi_default.par`)
- `test/`: `CTest` regression suite (`test/run_ctest.sh`, run via `cd build && ctest --output-on-failure`)
- `macro/`: Simulation, digitization, unpacking, calibration, reconstruction, analysis, and visualization macros

## Installation & Quick Start

### 1. Clone and Build

```bash
git clone https://github.com/Haojie-thu/CSHINEROOT.git
cd CSHINEROOT

# Loads the shared FairSoft/FairRoot installation on the ENPG server;
# on other Linux machines, export SIMPATH and FAIRROOTPATH first.
source ./env.sh

mkdir -p build && cd build
cmake ..
make -j8
cd ..

# Generate CSHINE+ detector geometries (includes automatic overlap checks)
root -l -b -q geometry/create_cshine_plus_geo.C
```

### 2. Visualization Guide (Shoot a Particle & Inspect in 3D)

You can inspect the full assembled geometry (vacuum target chamber, 12 SSDTs, CsI(Tl) Gamma EMC + 3 veto paddles, 60-unit Neutron Array) and simulated particle tracks in two ways:

#### Option A: VSCode Remote-SSH (no X11/OpenGL required)

Shoot any particle `(pdg, Ek_MeV, thetaDeg, phiDeg, nEvents, spreadDeg, outDir)` with trajectory storage enabled, then export the visualization bundle:

```bash
# Example 1: 20 protons (50 MeV) aimed at an SSDT telescope
root -l -b -q 'macro/run_single_test.C(2212, 50.0, 30.0, -22.0, 20, 2.5, "build/single_test")'

# Example 2: 30 neutrons (25 MeV) aimed at Neutron Wall 0 (R ~ 221 cm)
# root -l -b -q 'macro/run_single_test.C(2112, 25.0, 40.0, 173.0, 30, 2.0, "build/single_test")'

# Example 3: 20 gamma rays (20 MeV) aimed at the CsI(Tl) Gamma EMC + 3 veto paddles (R = 115 cm, az = +110 deg)
# root -l -b -q 'macro/run_single_test.C(22, 20.0, 110.0, 0.0, 20, 2.0, "build/single_test")'

# Export 4-panel PNG, interactive 3D HTML viewer, and ROOT summary with FAIRGeom
root -l -b -q 'macro/export_vis.C("build/single_test/single_sim.root", "build/single_test/single_par.root", "build/single_test")'
```

Open the generated outputs directly in VSCode Remote-SSH:
- `build/single_test/cshine_vis_3d.html`: interactive 3D orbit/zoom viewer with vacuum chamber, detectors, tracks, hits, and layer toggles (install the `Live Preview` extension -> right-click -> `Show Preview`)
- `build/single_test/cshine_vis_summary.root`: inspect the full 3D `TGeoManager` geometry under `FAIRGeom -> cave` using the `ROOT File Viewer` extension
- `build/single_test/cshine_layout_hits.png`: 4-panel static overview (XZ top view with vacuum chamber outline, XY front view, SSD/Gamma deposited energy spectra, neutron Birks light-yield spectrum)

#### Option B: Interactive 3D ROOT Event Display (`FairEventManager` / TEve)

If you connect with X11 forwarding (`ssh -Y enpg`) or run on a local Linux desktop, you can open FairRoot's interactive 3D OpenGL event display to step through events and inspect tracks and detector hits:

```bash
root -l 'macro/eventDisplay.C("build/single_test/single_sim.root", "build/single_test/single_par.root")'
```

*(Note: `run_single_test.C` enables `SetStoreTraj(kTRUE)` automatically. To view tracks from `run_sim.C` or `run_imqmd_sim.C`, temporarily set `run->SetStoreTraj(kTRUE)` in those macros.)*

### 3. Full Simulation, ImQMD+GEMINI & 2024 VME Unpacking

```bash
# Multi-species full-array simulation + digitization
root -l -b -q 'macro/run_sim.C(100, "build/sim.root", "build/par.root")'
root -l -b -q 'macro/run_digi.C("build/sim.root", "build/par.root", "build/digi.root")'

# ImQMD + GEMINI full MC pipeline (sim -> digi -> reco -> analysis)
root -l -b -q 'macro/run_imqmd_sim.C("input/sample_imqmd_gemini_4evt.dat", 4, "build/imqmd_sim.root", "build/imqmd_par.root")'
root -l -b -q 'macro/run_digi.C("build/imqmd_sim.root", "build/imqmd_par.root", "build/imqmd_digi.root")'
root -l -b -q 'macro/run_reco.C("build/imqmd_digi.root", "build/imqmd_reco.root")'
root -l -b -q 'macro/run_analysis_np.C("build/imqmd_reco.root", "build/analysis_np.root")'

# Decoupled 2024 RIBLL1 VME data pipeline (binary -> RawHit -> Cal E/T -> Reco)
root -l -b -q 'macro/make_sample_vme_bin.C("build/sample_2024.vme", 20)'
root -l -b -q 'macro/run_cal_2024.C("build/sample_2024.vme", "par/mapping_2024.txt", "build/cal_2024.root", -1)'
root -l -b -q 'macro/run_reco.C("build/cal_2024.root", "build/data_reco.root")'

# Run the full automated CTest regression suite
cd build && ctest --output-on-failure && cd ..
```
