// Single-photon benchmark simulation for the CsI(Tl) Gamma EMC + 3 veto paddles (Gamma module only).
// Supports v2024 (15 CsI, 7x7x25 cm^3) and v2027/v2030_plus (16 CsI, 7x7x25 cm^3) at R=115 cm, az=+110 deg.
//
// Usage:
//   root -l -b -q 'macro/run_gamma_emc_sim.C(20.0, 2000, "cshine_v2024_gamma.root", "build/gamma_emc/sim_csi_20MeV.root", "build/gamma_emc/par_csi_20MeV.root")'

#include "TMath.h"
#include "TSystem.h"
#include <iostream>

void run_gamma_emc_sim(Double_t eGammaMeV = 20.0,
                       Int_t nEvents      = 2000,
                       TString geoFile    = "cshine_v2024_gamma.root",
                       TString outFile    = "build/gamma_emc/sim_csi_20MeV.root",
                       TString parFile    = "build/gamma_emc/par_csi_20MeV.root") {
  gSystem->mkdir(gSystem->DirName(outFile.Data()), kTRUE);

  Double_t momGeV = eGammaMeV * 1e-3;

  // Aim at Gamma EMC center: az = +110 deg (beam-LEFT), R = 115 cm, y = 0 cm (NIMA 1070 / PRC 113)
  Double_t az = 110.0 * TMath::DegToRad();
  Double_t xC = 115.0 * TMath::Sin(az);
  Double_t yC = 0.0;
  Double_t zC = 115.0 * TMath::Cos(az);
  Double_t rC = TMath::Sqrt(xC * xC + yC * yC + zC * zC);
  Double_t thetaDeg = TMath::ACos(zC / rC) * TMath::RadToDeg();
  Double_t phiDeg   = TMath::ATan2(yC, xC) * TMath::RadToDeg();
  Double_t spread   = 1.0; // +/-1 deg keeps shower centered in EMC

  FairRunSim* run = new FairRunSim();
  run->SetName("TGeant4");
  run->SetOutputFile(outFile);
  run->SetMaterials("media.geo");

  FairModule* cave = new CshineCave("CAVE");
  cave->SetGeometryFileName("cave.geo");
  run->AddModule(cave);

  CshineGamma* gamma = new CshineGamma("CshineGamma", kTRUE);
  gamma->SetGeometryFileName(geoFile);
  run->AddModule(gamma);

  FairPrimaryGenerator* primGen = new FairPrimaryGenerator();
  FairBoxGenerator* gGen = new FairBoxGenerator(22, 1);
  gGen->SetPRange(momGeV, momGeV);
  gGen->SetThetaRange(thetaDeg - spread, thetaDeg + spread);
  gGen->SetPhiRange(phiDeg - spread, phiDeg + spread);
  gGen->SetXYZ(0., 0., 0.);
  primGen->AddGenerator(gGen);

  run->SetGenerator(primGen);
  run->SetStoreTraj(kFALSE);
  run->Init();

  FairRuntimeDb* rtdb = run->GetRuntimeDb();
  FairParRootFileIo* parOut = new FairParRootFileIo(kTRUE);
  parOut->open(parFile.Data());
  rtdb->setOutput(parOut);
  rtdb->saveOutput();

  run->Run(nEvents);

  std::cout << "[OK] Gamma EMC sim: E=" << eGammaMeV << " MeV, geo=" << geoFile
            << ", N=" << nEvents << " -> " << outFile << std::endl;
}
