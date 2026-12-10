// Run CSHINE+ Geant4 simulation driven by ImQMD+GEMINI event file
void run_imqmd_sim(TString inFile  = "input/sample_imqmd_gemini_4evt.dat",
                   Int_t nEvents   = 4,
                   TString outFile = "build/imqmd_sim.root",
                   TString parFile = "build/imqmd_par.root",
                   Bool_t onlyNucleons = kTRUE) {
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

  FairPrimaryGenerator* primGen = new FairPrimaryGenerator();
  CshineImqmdGenerator* imqmdGen = new CshineImqmdGenerator(inFile.Data());
  imqmdGen->SetOnlyNucleons(onlyNucleons);
  primGen->AddGenerator(imqmdGen);

  run->SetGenerator(primGen);
  run->SetStoreTraj(kFALSE);
  run->Init();

  FairRuntimeDb* rtdb = run->GetRuntimeDb();
  FairParRootFileIo* parOut = new FairParRootFileIo(kTRUE);
  parOut->open(parFile.Data());
  rtdb->setOutput(parOut);
  rtdb->saveOutput();

  run->Run(nEvents);
  std::cout << "[OK] ImQMD+GEMINI simulation finished -> " << outFile << std::endl;
}
