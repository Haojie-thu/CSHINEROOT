// Run CSHINE+ Geant4 simulation driven by ImQMD+GEMINI event file.
// eBeamMeVu > 0 applies a relativistic CM -> Lab boost along +Z (set 0 if input is already in Lab).
void run_imqmd_sim(TString inFile  = "input/sample_imqmd_gemini_4evt.dat",
                   Int_t nEvents   = 4,
                   TString outFile = "build/imqmd_sim.root",
                   TString parFile = "build/imqmd_par.root",
                   Bool_t onlyNucleons = kFALSE,
                   Double_t eBeamMeVu  = 25.0,
                   Double_t projA      = 124.0,
                   Double_t targA      = 124.0,
                   Bool_t storeTraj    = kFALSE) {
  FairRunSim* run = new FairRunSim();
  run->SetName("TGeant4");
  run->SetOutputFile(outFile);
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
  CshineImqmdGenerator* imqmdGen = new CshineImqmdGenerator(inFile.Data());
  imqmdGen->SetOnlyNucleons(onlyNucleons);
  if (eBeamMeVu > 0.) {
    imqmdGen->SetBeamEnergyMeVPerU(eBeamMeVu, projA, targA);
  }
  primGen->AddGenerator(imqmdGen);

  run->SetGenerator(primGen);
  run->SetStoreTraj(storeTraj);
  run->Init();

  FairRuntimeDb* rtdb = run->GetRuntimeDb();
  FairParRootFileIo* parOut = new FairParRootFileIo(kTRUE);
  parOut->open(parFile.Data());
  rtdb->setOutput(parOut);
  rtdb->saveOutput();

  run->Run(nEvents);
  std::cout << "[OK] ImQMD+GEMINI simulation finished -> " << outFile << std::endl;
}
