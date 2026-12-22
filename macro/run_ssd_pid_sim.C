// Single-species charged-particle simulation into SSDT #0 (SSD only).
// Tests L1 (300 um Si) + L2 (1000 um DSSD) + CsI(Tl) (5 cm) DeltaE-E PID.
//
// Usage:
//   root -l -b -q 'macro/run_ssd_pid_sim.C(1, 1, 1500, "build/ssd_pid/sim_p.root", "build/ssd_pid/par_p.root")'
//   root -l -b -q 'macro/run_ssd_pid_sim.C(2, 4, 1500, "build/ssd_pid/sim_a.root", "build/ssd_pid/par_a.root")'

#include "TDatabasePDG.h"
#include "TParticlePDG.h"
#include "TMath.h"
#include "TSystem.h"
#include <iostream>

void run_ssd_pid_sim(Int_t Z = 1,
                     Int_t A = 1,
                     Int_t nEvents = 1500,
                     TString outFile = "build/ssd_pid/sim_p.root",
                     TString parFile = "build/ssd_pid/par_p.root",
                     TString geoFile = "cshine_v2030_plus_ssd.root") {
  gSystem->mkdir(gSystem->DirName(outFile.Data()), kTRUE);

  // Kinetic energy per nucleon range: 8 to 60 MeV/u (covers L1-L2 stopping and L2-CsI punch-through)
  const Double_t amuGeV = 0.9314941;
  Double_t massGeV = (Z == 1 && A == 1) ? 0.9382721 : (A * amuGeV);
  Double_t eMinGeV = 0.008 * A;
  Double_t eMaxGeV = 0.060 * A;
  Double_t pMinGeV = TMath::Sqrt(eMinGeV * eMinGeV + 2.0 * massGeV * eMinGeV);
  Double_t pMaxGeV = TMath::Sqrt(eMaxGeV * eMaxGeV + 2.0 * massGeV * eMaxGeV);

  // Aim cleanly at SSDT #0 center (R = 42.0 cm, theta_lab = 30 deg, phi_lab = 62 deg, beam-RIGHT upper)
  const Double_t rSsd = 42.0;
  const Double_t thR  = 30.0 * TMath::DegToRad();
  const Double_t phR  = 62.0 * TMath::DegToRad();
  Double_t xC = -rSsd * TMath::Sin(thR) * TMath::Sin(phR);
  Double_t yC =  rSsd * TMath::Sin(thR) * TMath::Cos(phR);
  Double_t zC =  rSsd * TMath::Cos(thR);
  Double_t thetaDeg = TMath::ACos(zC / rSsd) * TMath::RadToDeg();
  Double_t phiDeg   = TMath::ATan2(yC, xC) * TMath::RadToDeg();
  Double_t spread   = 2.5; // +/-2.5 deg stays cleanly inside +/-4.9 deg Si wafer at R_L1 = 37 cm

  FairRunSim* run = new FairRunSim();
  run->SetName("TGeant4");
  run->SetOutputFile(outFile);
  run->SetMaterials("media.geo");

  FairModule* cave = new CshineCave("CAVE");
  cave->SetGeometryFileName("cave.geo");
  run->AddModule(cave);

  CshineSsd* ssd = new CshineSsd("CshineSsd", kTRUE);
  ssd->SetGeometryFileName(geoFile);
  run->AddModule(ssd);

  Int_t pdg = 2212;
  if (!(Z == 1 && A == 1)) {
    TString ionName = Form("Ion_Z%d_A%d", Z, A);
    FairIon* ion = new FairIon(ionName.Data(), Z, A, Z);
    run->AddNewIon(ion);
    pdg = 1000000000 + Z * 10000 + A * 10;
  }

  FairPrimaryGenerator* primGen = new FairPrimaryGenerator();
  FairBoxGenerator* boxGen = new FairBoxGenerator(pdg, 1);
  boxGen->SetPRange(pMinGeV, pMaxGeV);
  boxGen->SetThetaRange(thetaDeg - spread, thetaDeg + spread);
  boxGen->SetPhiRange(phiDeg - spread, phiDeg + spread);
  boxGen->SetXYZ(0., 0., 0.);
  primGen->AddGenerator(boxGen);

  run->SetGenerator(primGen);
  run->SetStoreTraj(kFALSE);
  run->Init();

  FairRuntimeDb* rtdb = run->GetRuntimeDb();
  FairParRootFileIo* parOut = new FairParRootFileIo(kTRUE);
  parOut->open(parFile.Data());
  rtdb->setOutput(parOut);
  rtdb->saveOutput();

  run->Run(nEvents);

  std::cout << "[OK] SSD PID sim: Z=" << Z << " A=" << A
            << " (p=" << pMinGeV << ".." << pMaxGeV << " GeV/c, N=" << nEvents << ")"
            << " -> " << outFile << std::endl;
}
