# CSHINEROOT

**English** | [中文版](README_zh.md)

Unified Geant4 simulation, parameterized digitization, and VME raw-data unpacking framework for **CSHINE / CSHINE+**, built on **FairRoot v18.0.6**.

## Directory Structure

- `CshineData/`: Core MC data structures (`CshineStack`, `CshineMCTrack`, `CshineDetectorList`)
- `passive/`: Passive volumes (`CshineCave`, etc.)
- `geometry/`: `create_cshine_plus_geo.C` (generates overlap-free CSHINE+ `v2026_plus` TGeo geometries, including the vacuum target chamber) and `media.geo`
- `gconfig/`: Geant4 VMC configuration (`QGSP_BIC_HP` enabled by default for high-precision low-energy neutron transport)
- `ssd/`: 12 SSDT telescopes (L1 Si + L2 DSSD + 3×3 CsI, enclosed in the vacuum target chamber) Geant4 simulation and parameterized digitizer
- `gamma/`: 4×4 LYSO Gamma electromagnetic calorimeter Geant4 simulation and parameterized digitizer
- `neutron/`: 3×20 (60-unit) plastic-scintillator neutron array Geant4 simulation (with step-level Birks quenching) and parameterized digitizer
- `generators/`: `CshineImqmdGenerator` (reads ImQMD+GEMINI events with CM→Lab Lorentz boost, impact parameter `b` propagation, and automatic ion registration)
- `imqmd_gemini/`: Group ImQMD + GEMINI hybrid simulation sources and analysis pipeline scripts
- `unpack/`: 2024 RIBLL1 VME raw binary unpacker (`CshineVmeSource`, `CshineVmeMapping`, `CshineVmeRawHit`, `CshineAuxDigi`)
- `par/`: Authoritative 2024 865-channel VME mapping table (`mapping_2024.txt`)
- `macro/`: Simulation, digitization, unpacking, and visualization macros (`run_single_test.C`, `export_vis.C`, `run_sim.C`, `run_digi.C`, `run_imqmd_sim.C`, `run_unpack_2024.C`, `make_sample_vme_bin.C`)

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

### 2. Single-Particle Quick Test & VSCode Visualization

```bash
# Shoot 20 protons (50 MeV) toward an SSDT telescope
root -l -b -q 'macro/run_single_test.C(2212, 50.0, 36.0, -20.0, 20, 4.0, "build/single_test")'

# Export a 4-panel PNG overview, interactive 3D HTML viewer, and ROOT summary with FAIRGeom
root -l -b -q 'macro/export_vis.C("build/single_test/single_sim.root", "build/single_test/single_par.root", "build/single_test")'
```

Recommended previews in VSCode Remote-SSH:
- `build/single_test/cshine_layout_hits.png`: 4-panel overview (XZ top view, XY front view, SSD/Gamma deposited energy spectra, neutron Birks light-yield spectrum)
- `build/single_test/cshine_vis_3d.html`: interactive 3D orbit/zoom viewer (open via the `Live Preview` extension -> `Show Preview`)
- `build/single_test/cshine_vis_summary.root`: inspect the 3D geometry under `FAIRGeom -> cave` using the `ROOT File Viewer` extension

### 3. Full Simulation, ImQMD+GEMINI & 2024 VME Unpacking

```bash
# Multi-species full-array simulation + digitization
root -l -b -q 'macro/run_sim.C(100, "build/sim.root", "build/par.root")'
root -l -b -q 'macro/run_digi.C("build/sim.root", "build/par.root", "build/digi.root")'

# ImQMD + GEMINI event-driven simulation (default: 25 MeV/u 124Sn+124Sn CM->Lab boost, full fragments)
root -l -b -q 'macro/run_imqmd_sim.C("input/sample_imqmd_gemini_4evt.dat", 4, "build/imqmd_sim.root", "build/imqmd_par.root", kFALSE, 25.0, 124.0, 124.0)'

# 2024 RIBLL1 VME raw binary unpacking (synthetic test stream)
root -l -b -q 'macro/make_sample_vme_bin.C("build/sample_2024.vme", 20)'
root -l -b -q 'macro/run_unpack_2024.C("build/sample_2024.vme", "par/mapping_2024.txt", "build/unpack.root", -1)'
```
