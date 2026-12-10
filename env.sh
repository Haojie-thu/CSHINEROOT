#!/bin/bash
# Portable environment setup for CSHINEROOT.
# On ENPG server it automatically uses the shared FairSoft/FairRoot installation.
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
export ROOT_INCLUDE_PATH="${CSHINE_DIR}/CshineData:${CSHINE_DIR}/ssd:${CSHINE_DIR}/gamma:${CSHINE_DIR}/neutron:${CSHINE_DIR}/unpack:${CSHINE_DIR}/generators:${ROOT_INCLUDE_PATH}"
