#!/bin/bash
# Self-contained, portable environment setup for CSHINEROOT.
# - Safe for any user on ENPG server (even if ~/.bashrc loads Conda, ROOT 6.26+, or Geant4 11).
# - On non-ENPG machines, pre-export SIMPATH and FAIRROOTPATH before sourcing.

CSHINE_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"

# 1. Clear potentially conflicting Geant4 / ROOT / CMake variables from user ~/.bashrc
unset Geant4_DIR G4INSTALL G4INCLUDE G4LIB G4BIN
unset G4LEDATA G4LEVELGAMMADATA G4NEUTRONHPDATA G4NEUTRONXSDATA G4PIIDATA
unset G4RADIOACTIVEDATA G4REALSURFACEDATA G4SAIDXSDATA G4ABLADATA G4ENSDFSTATEDATA
unset ROOT_DIR CMAKE_PREFIX_PATH

# 2. Set core FairSoft / FairRoot paths (default to ENPG shared installation)
export SIMPATH="${SIMPATH:-/data/CEE/NEW_qz/fairsoft_may18p1_root6/installation}"
export ROOTSYS="${SIMPATH}"
export FAIRROOTPATH="${FAIRROOTPATH:-/data/CEE/NEW_qz/fairroot_v18.0.6-fairsoft_may18p1_root6}"

# 3. Source official FairRootConfig.sh first (sets all G4 data, VMC, VGM, ROOT, LD_LIBRARY_PATH)
if [ -f "${FAIRROOTPATH}/bin/FairRootConfig.sh" ]; then
  source "${FAIRROOTPATH}/bin/FairRootConfig.sh"
fi

# 4. If CSHINEROOT is already built, source build/config.sh to register local libs
export VMCWORKDIR="${CSHINE_DIR}"
if [ -f "${CSHINE_DIR}/build/config.sh" ]; then
  source "${CSHINE_DIR}/build/config.sh"
fi

# 5. Ensure system GCC/G++ (avoid Conda compiler ABI mismatch on ENPG)
if [ -x /usr/bin/gcc ] && [ -x /usr/bin/g++ ]; then
  export CC="${CC:-/usr/bin/gcc}"
  export CXX="${CXX:-/usr/bin/g++}"
fi

# 6. Guarantee FairRoot/FairSoft and CSHINEROOT libs/headers are on PATH & LD_LIBRARY_PATH
export PATH="${FAIRROOTPATH}/bin:${SIMPATH}/bin:${PATH}"
export LD_LIBRARY_PATH="${CSHINE_DIR}/build/lib:${FAIRROOTPATH}/lib:${SIMPATH}/lib:${LD_LIBRARY_PATH}"
export ROOT_INCLUDE_PATH="${CSHINE_DIR}/CshineData:${CSHINE_DIR}/ssd:${CSHINE_DIR}/gamma:${CSHINE_DIR}/neutron:${CSHINE_DIR}/unpack:${CSHINE_DIR}/generators:${ROOT_INCLUDE_PATH}"

# 7. Prepend CMake 3.24 LAST so it always takes precedence over FairSoft's cmake 3.11
CMAKE324_PREFIX="${CMAKE324_PREFIX:-/data4/qinz18/Fun/SLAM/3rdparty_install/usr/local}"
if [ -x "${CMAKE324_PREFIX}/bin/cmake" ]; then
  export PATH="${CMAKE324_PREFIX}/bin:${PATH}"
  if [ -d "${CMAKE324_PREFIX}/lib" ]; then
    export LD_LIBRARY_PATH="${CMAKE324_PREFIX}/lib:${LD_LIBRARY_PATH}"
  fi
fi
