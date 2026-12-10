#!/bin/bash
# Portable environment setup for CSHINEROOT.
# On ENPG server it automatically uses the shared FairSoft/FairRoot installation
# and prepends CMake 3.24 so all users get a consistent CMake version.
# On other machines, pre-export SIMPATH and FAIRROOTPATH before sourcing this script.

export SIMPATH="${SIMPATH:-/data/CEE/NEW_qz/fairsoft_may18p1_root6/installation}"
export ROOTSYS="${ROOTSYS:-${SIMPATH}}"
export FAIRROOTPATH="${FAIRROOTPATH:-/data/CEE/NEW_qz/fairroot_v18.0.6-fairsoft_may18p1_root6}"

export PATH="${FAIRROOTPATH}/bin:${SIMPATH}/bin:${PATH}"
export LD_LIBRARY_PATH="${FAIRROOTPATH}/lib:${SIMPATH}/lib:${LD_LIBRARY_PATH}"

CSHINE_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
export VMCWORKDIR="${CSHINE_DIR}"
if [ -f "${CSHINE_DIR}/build/config.sh" ]; then
  source "${CSHINE_DIR}/build/config.sh"
fi

# Prepend CMake 3.24 AFTER build/config.sh so config.sh does not override it back to 3.11
CMAKE324_PREFIX="${CMAKE324_PREFIX:-/data4/qinz18/Fun/SLAM/3rdparty_install/usr/local}"
if [ -x "${CMAKE324_PREFIX}/bin/cmake" ]; then
  export PATH="${CMAKE324_PREFIX}/bin:${PATH}"
  if [ -d "${CMAKE324_PREFIX}/lib" ]; then
    export LD_LIBRARY_PATH="${CMAKE324_PREFIX}/lib:${LD_LIBRARY_PATH}"
  fi
fi

export ROOT_INCLUDE_PATH="${CSHINE_DIR}/CshineData:${CSHINE_DIR}/ssd:${CSHINE_DIR}/gamma:${CSHINE_DIR}/neutron:${CSHINE_DIR}/unpack:${CSHINE_DIR}/generators:${ROOT_INCLUDE_PATH}"
