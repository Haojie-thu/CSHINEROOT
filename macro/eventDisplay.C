// Interactive 3D ROOT TEve Event Display (FairEventManager) for CSHINEROOT.
// Requires X11 forwarding (e.g. `ssh -Y enpg`) or a local X display.
//
// Usage:
//   root -l 'macro/eventDisplay.C("build/single_test/single_sim.root", "build/single_test/single_par.root")'
//   Pass showChamber=kTRUE as 4th argument to display the outer Al target chamber shell.
//
// Exiting cleanly: type `.q` at the `root [1]` terminal prompt (avoid clicking the
// window's top-right X button, which can segfault ROOT 6.12 TEve on teardown).

#include "TGeoManager.h"
#include "TGeoVolume.h"
#include "TSystem.h"
#include <iostream>

void eventDisplay(TString inputFile   = "build/single_test/single_sim.root",
                  TString parFile     = "build/single_test/single_par.root",
                  TString outFile     = "build/single_test/event_display_out.root",
                  Bool_t  showChamber = kFALSE) {
  if (gSystem->AccessPathName(inputFile.Data())) {
    std::cerr << "[ERROR] Input simulation file not found: " << inputFile << std::endl;
    std::cerr << "        Run macro/run_single_test.C first." << std::endl;
    return;
  }
  if (gSystem->AccessPathName(parFile.Data())) {
    std::cerr << "[ERROR] Parameter file not found: " << parFile << std::endl;
    return;
  }

  FairRunAna* fRun = new FairRunAna();
  FairFileSource* fFileSource = new FairFileSource(inputFile);
  fRun->SetSource(fFileSource);
  fRun->SetSink(new FairRootFileSink(outFile.Data()));

  FairRuntimeDb* rtdb = fRun->GetRuntimeDb();
  FairParRootFileIo* parInput = new FairParRootFileIo();
  parInput->open(parFile.Data());
  rtdb->setFirstInput(parInput);

  FairEventManager* fMan = new FairEventManager();

  // Monte Carlo trajectories (GeoTracks) + hits for all active CSHINE+ detectors
  FairMCTracks* mcTracks         = new FairMCTracks("Monte-Carlo Tracks");
  FairMCPointDraw* ssdPoints     = new FairMCPointDraw("CshineSsdPoint",     kPink + 1,   kFullSquare);
  FairMCPointDraw* gammaPoints   = new FairMCPointDraw("CshineGammaPoint",   kOrange + 1, kFullCircle);
  FairMCPointDraw* neutronPoints = new FairMCPointDraw("CshineNeutronPoint", kGreen + 2,  kFullTriangleUp);
  FairMCPointDraw* t0MultiPoints = new FairMCPointDraw("CshineT0MultiPoint", kCyan + 1,   kFullDiamond);

  fMan->AddTask(mcTracks);
  fMan->AddTask(ssdPoints);
  fMan->AddTask(gammaPoints);
  fMan->AddTask(neutronPoints);
  fMan->AddTask(t0MultiPoints);

  // visLevel=1, visOption=3 displays the full nested TGeo hierarchy
  fMan->Init(1, 3);

  // Hide the Al target chamber shell by default so inner SSDTs, T0, and Multiplicity are unobstructed
  if (!showChamber && gGeoManager) {
    if (TGeoVolume* vWall = gGeoManager->GetVolume("TargetChamberWall"))   vWall->SetVisibility(kFALSE);
    if (TGeoVolume* vCap  = gGeoManager->GetVolume("TargetChamberEndCap")) vCap->SetVisibility(kFALSE);
    gGeoManager->RefreshPhysicalNodes(kFALSE);
  }
}
