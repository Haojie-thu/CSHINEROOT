// Run parameterized digitization for SSD, Gamma, and Neutron detectors
void run_digi(TString inFile = "build/test_sim.root",
              TString parFile = "build/test_par.root",
              TString outFile = "build/test_digi.root") {
  FairRunAna* run = new FairRunAna();
  FairFileSource* source = new FairFileSource(inFile);
  run->SetSource(source);
  run->SetSink(new FairRootFileSink(outFile));

  FairRuntimeDb* rtdb = run->GetRuntimeDb();
  FairParRootFileIo* parIn = new FairParRootFileIo();
  parIn->open(parFile.Data());
  rtdb->setFirstInput(parIn);

  CshineSsdDigitizer* ssdDigi = new CshineSsdDigitizer();
  run->AddTask(ssdDigi);

  CshineGammaDigitizer* gammaDigi = new CshineGammaDigitizer();
  run->AddTask(gammaDigi);

  CshineNeutronDigitizer* neutronDigi = new CshineNeutronDigitizer();
  run->AddTask(neutronDigi);

  CshineT0MultiDigitizer* t0multiDigi = new CshineT0MultiDigitizer();
  run->AddTask(t0multiDigi);

  run->Init();
  run->Run(0, 0);
  std::cout << "[OK] Digitization finished -> " << outFile << std::endl;
}
