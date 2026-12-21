// Run full CSHINE+ Geant4 simulation (SSD + Gamma + Neutron)
void run_sim(Int_t nEvents = 200, TString outFile = "cshine_sim.root", TString parFile = "cshine_par.root") {
  TStopwatch timer;
  timer.Start();

  FairRunSim* run = new FairRunSim();
  run->SetName("TGeant4");
  run->SetOutputFile(outFile);
  run->SetMaterials("media.geo");

  // Cave (world volume)
  FairModule* cave = new CshineCave("CAVE");
  cave->SetGeometryFileName("cave.geo");
  run->AddModule(cave);

  // Active detectors: CSHINE+ layout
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

  // Primary generator: multi-species test cocktail aimed at SSD, Gamma, and Neutron arrays
  FairPrimaryGenerator* primGen = new FairPrimaryGenerator();

  // 1) Protons into SSD telescopes (p = 0.25-0.45 GeV/c, ~30-100 MeV)
  FairBoxGenerator* pGen = new FairBoxGenerator(2212, 2);
  pGen->SetPRange(0.25, 0.45);
  pGen->SetThetaRange(25., 85.);
  pGen->SetPhiRange(-180., 180.);
  pGen->SetXYZ(0., 0., 0.);
  primGen->AddGenerator(pGen);

  // 2) Gammas into 4x4 CsI(Tl) EMC + 3 Veto (10-40 MeV)
  FairBoxGenerator* gGen = new FairBoxGenerator(22, 2);
  gGen->SetPRange(0.010, 0.040);
  gGen->SetThetaRange(85., 120.);
  gGen->SetPhiRange(-30., 15.);
  gGen->SetXYZ(0., 0., 0.);
  primGen->AddGenerator(gGen);

  // 3) Neutrons into 3x20 Neutron walls (p = 0.10-0.30 GeV/c, ~5-47 MeV)
  FairBoxGenerator* nGen = new FairBoxGenerator(2112, 4);
  nGen->SetPRange(0.10, 0.30);
  nGen->SetThetaRange(15., 115.);
  nGen->SetPhiRange(-180., 180.);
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
  rtdb->print();

  run->Run(nEvents);

  timer.Stop();
  std::cout << "[OK] Simulation finished: " << nEvents << " events in "
            << timer.RealTime() << " s." << std::endl;
}
