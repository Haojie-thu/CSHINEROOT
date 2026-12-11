# Upstream ImQMD + GEMINI Event Generator Sources

This directory archives the group's upstream Fortran **ImQMD** transport code (`imqmd_src/`) and **GEMINI++** statistical de-excitation hybrid bridge (`gemini_hybrid/`).

## Interface Boundary with CSHINEROOT

`imqmd_gemini/` is **not** compiled by the FairRoot CMake build. It runs offline (typically on HPC) and communicates with `CSHINEROOT` strictly through plain-text event files read by `generators/CshineImqmdGenerator`:

```text
<nParticles> <impactParam_fm> <eventID> [...]
<Z> <N> <px_MeVc> <py_MeVc> <pz_MeVc> [...]
...
```

- Momenta in the CM frame are boosted to the fixed-target lab frame inside `CshineImqmdGenerator::SetBeamEnergyMeVPerU(eBeamMeVu, projA, targA)`.
- See `input/sample_imqmd_gemini_4evt.dat` for a 4-event reference file and `gemini_hybrid/README.md` for HPC pipeline details.
