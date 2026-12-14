// Single-neutron intrinsic efficiency benchmark simulation (Neutron Array only).
// Uses cshine_v2027_neutron.root:
//   wallIdx = 0 -> Wall 0 at +38 deg (15x15x15 cm^3, identical to 2024 CSHINE)
//   wallIdx = 1 -> Wall 1 at -38 deg (15x15x10 cm^3, new CSHINE+ batch)
//
// Usage:
//   root -l -b -q 'macro/run_neutron_eff_sim.C(25.0, 0, 2000, "build/n_eff/sim_w0_25MeV.root", "build/n_eff/par_w0_25MeV.root")'

#include "TDatabasePDG.h"
#include "TParticlePDG.h"
#include "TMath.h"
#include "TSystem.h"
#include <iostream>

void run_neutron_eff_sim(Double_t eKinMeV = 25.0,
                         Int_t wallIdx    = 0,
                         Int_t nEvents    = 2000,
                         TString outFile  = "build/n_eff/sim_w0_25MeV.root",
                         TString parFile  = "build/n_eff/par_w0_25MeV.root",
                         TString geoFile  = "cshine_v2027_neutron.root") {
  gSystem->mkdir(gSystem->DirName(outFile.Data()), kTRUE);

  // Relativistic momentum [GeV/c] for a neutron (PDG 2112)
  TParticlePDG* nPart = TDatabasePDG::Instance()->GetParticle(2112);
  Double_t massGeV = nPart ? nPart->Mass() : 0.9395654;
  Double_t eKinGeV = eKinMeV * 1e-3;
  Double_t momGeV  = TMath::Sqrt(eKinGeV * eKinGeV + 2.0 * massGeV * eKinGeV);

  // Aim cleanly at the center of the central-upper unit (col=0, row=2, y=+8.5 cm, R=114 cm)
  // Avoids the 2 cm vertical gap at y=0 between row 1 (-8.5 cm) and row 2 (+8.5 cm).
  Double_t wallAzDeg = (wallIdx == 0) ? 38.0 : -38.0;
  Double_t wallAzRad = wallAzDeg * TMath::DegToRad();
  Double_t xC = 114.0 * TMath::Sin(wallAzRad);
  Double_t yC = 8.5;
  Double_t zC = 114.0 * TMath::Cos(wallAzRad);
  Double_t rC = TMath::Sqrt(xC * xC + yC * yC + zC * zC);

  Double_t thetaDeg = TMath::ACos(zC / rC) * TMath::RadToDeg();
  Double_t phiDeg   = TMath::ATan2(yC, xC) * TMath::RadToDeg();
  Double_t spread   = 1.5; // +/-1.5 deg stays well inside the +/-3.76 deg face of one 15x15 cm^2 unit

  FairRunSim* run = new FairRunSim();
  run->SetName("TGeant4");
  run->SetOutputFile(outFile);
  run->SetMaterials("media.geo");

  FairModule* cave = new CshineCave("CAVE");
  cave->SetGeometryFileName("cave.geo");
  run->AddModule(cave);

  CshineNeutron* neutron = new CshineNeutron("CshineNeutron", kTRUE);
  neutron->SetGeometryFileName(geoFile);
  run->AddModule(neutron);

  FairPrimaryGenerator* primGen = new FairPrimaryGenerator();
  FairBoxGenerator* nGen = new FairBoxGenerator(2112, 1);
  nGen->SetPRange(momGeV, momGeV);
  nGen->SetThetaRange(thetaDeg - spread, thetaDeg + spread);
  nGen->SetPhiRange(phiDeg - spread, phiDeg + spread);
  nGen->SetXYZ(0., 0., 0.);
  primGen->AddGenerator(nGen);

  run->SetGenerator(primGen);
  run->SetStoreTraj(kFALSE);
  run->Init();

  FairRuntimeDb* rtdb = run->GetRuntimeDb();
  FairParRootFileIo* parOut = new FairParRootFileIo(kTRUE);
  parOut->open(parFile.Data());
  rtdb->setOutput(parOut);
  rtdb->saveOutput();

  run->Run(nEvents);

  std::cout << "[OK] Neutron eff sim: Wall " << wallIdx
            << " (" << ((wallIdx == 0) ? "15cm" : "10cm") << ")"
            << ", En=" << eKinMeV << " MeV, N=" << nEvents
            << " -> " << outFile << std::endl;
}
