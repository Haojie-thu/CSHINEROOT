// Quick single-particle test interface for CSHINEROOT with automatic VSCode-ready visualization export.
//
// Examples:
//   Proton (50 MeV) into SSDT #9 (theta=30 deg, phi=-22 deg):
//     root -l -b -q 'macro/run_single_test.C(2212, 50.0, 30.0, -22.0, 20)'
//   Neutron (25 MeV) into Neutron Wall 0 (theta=40 deg, phi=173 deg):
//     root -l -b -q 'macro/run_single_test.C(2112, 25.0, 40.0, 173.0, 30)'
//   Gamma (20 MeV) into CsI(Tl) EMC + Veto (theta=110 deg, phi=0 deg):
//     root -l -b -q 'macro/run_single_test.C(22, 20.0, 110.0, 0.0, 20)'

#include "TDatabasePDG.h"
#include "TParticlePDG.h"
#include "TMath.h"
#include "TSystem.h"
#include "TROOT.h"
#include <iostream>

void run_single_test(Int_t pdg = 2212,
                     Double_t kineticEnergyMeV = 50.0,
                     Double_t thetaDeg = 36.0,
                     Double_t phiDeg   = 0.0,
                     Int_t nEvents     = 20,
                     Double_t spreadDeg = 3.0,
                     TString outDir    = "build/single_test") {
  gSystem->mkdir(outDir.Data(), kTRUE);
  TString simFile = Form("%s/single_sim.root", outDir.Data());
  TString parFile = Form("%s/single_par.root", outDir.Data());

  // Compute relativistic momentum (GeV/c) from kinetic energy (MeV)
  TParticlePDG* part = TDatabasePDG::Instance()->GetParticle(pdg);
  Double_t massGeV = part ? part->Mass() : 0.0;
  Double_t eKinGeV = kineticEnergyMeV * 1e-3;
  Double_t momGeV  = TMath::Sqrt(eKinGeV * eKinGeV + 2.0 * massGeV * eKinGeV);

  std::cout << "[INFO] Single-particle test: PDG=" << pdg
            << " (" << (part ? part->GetName() : "unknown") << ")"
            << " Ek=" << kineticEnergyMeV << " MeV (p=" << momGeV << " GeV/c)"
            << " theta=" << thetaDeg << " deg, phi=" << phiDeg << " deg, N=" << nEvents << std::endl;

  FairRunSim* run = new FairRunSim();
  run->SetName("TGeant4");
  run->SetOutputFile(simFile);
  run->SetMaterials("media.geo");

  FairModule* cave = new CshineCave("CAVE");
  cave->SetGeometryFileName("cave.geo");
  run->AddModule(cave);

  CshineSsd* ssd = new CshineSsd("CshineSsd", kTRUE);
  ssd->SetGeometryFileName("cshine_plus_ssd.root");
  run->AddModule(ssd);

  CshineGamma* gamma = new CshineGamma("CshineGamma", kTRUE);
  gamma->SetGeometryFileName("cshine_plus_gamma.root");
  run->AddModule(gamma);

  CshineNeutron* neutron = new CshineNeutron("CshineNeutron", kTRUE);
  neutron->SetGeometryFileName("cshine_plus_neutron.root");
  run->AddModule(neutron);

  CshineT0Multi* t0multi = new CshineT0Multi("CshineT0Multi", kTRUE);
  t0multi->SetGeometryFileName("cshine_plus_t0multi.root");
  run->AddModule(t0multi);

  FairPrimaryGenerator* primGen = new FairPrimaryGenerator();
  FairBoxGenerator* boxGen = new FairBoxGenerator(pdg, 1);
  boxGen->SetPRange(momGeV, momGeV);
  boxGen->SetThetaRange(TMath::Max(0.1, thetaDeg - spreadDeg), TMath::Min(179.9, thetaDeg + spreadDeg));
  boxGen->SetPhiRange(phiDeg - spreadDeg, phiDeg + spreadDeg);
  boxGen->SetXYZ(0., 0., 0.);
  primGen->AddGenerator(boxGen);

  run->SetGenerator(primGen);
  run->SetStoreTraj(kTRUE); // Store GeoTracks for 3D visualization
  run->Init();

  FairRuntimeDb* rtdb = run->GetRuntimeDb();
  FairParRootFileIo* parOut = new FairParRootFileIo(kTRUE);
  parOut->open(parFile.Data());
  rtdb->setOutput(parOut);
  rtdb->saveOutput();

  run->Run(nEvents);

  // Export full assembled CSHINE+ geometry (TGeoManager) for ROOT File Viewer / JSROOT
  if (gGeoManager) {
    TString geoOut = Form("%s/cshine_plus_full_geo.root", outDir.Data());
    gGeoManager->Export(geoOut.Data(), "FAIRGeom");
    std::cout << "[OK] Exported full TGeoManager geometry -> " << geoOut << std::endl;
  }

  std::cout << "[OK] Single-particle simulation done -> " << simFile << std::endl;
  std::cout << "[INFO] To export PNG + 3D HTML + summary ROOT, run:\n"
            << "       root -l -b -q 'macro/export_vis.C(\"" << simFile << "\", \"" << parFile << "\", \"" << outDir << "\")'" << std::endl;
}
