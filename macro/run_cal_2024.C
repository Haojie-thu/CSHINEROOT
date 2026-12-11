// Decoupled 2-stage 2024 VME pipeline:
//   Stage 1: CshineVmeSource (SetDirectDigi(kFALSE)) -> raw CshineVmeRawHit tree
//   Stage 2: CshineVmeCalTask (par/mapping_2024.txt) -> calibrated E/T detector Digis
void run_cal_2024(TString rawFile = "build/sample_2024.vme",
                  TString calFile = "par/mapping_2024.txt",
                  TString outFile = "build/cal_2024.root",
                  Int_t nEvents   = -1,
                  Double_t t0OffNs = 0.0) {
  FairRunOnline* run = new FairRunOnline();
  CshineVmeSource* source = new CshineVmeSource(rawFile.Data(), calFile.Data());
  source->SetDirectDigi(kFALSE); // pure raw unpacking; calibration owned by CshineVmeCalTask
  run->SetSource(source);
  run->SetSink(new FairRootFileSink(outFile));

  CshineVmeCalTask* calTask = new CshineVmeCalTask();
  calTask->SetCalFile(calFile.Data());
  calTask->SetT0OffsetNs(t0OffNs);
  run->AddTask(calTask);

  run->Init();
  if (nEvents < 0) run->Run(-1, 0);
  else             run->Run(0, nEvents);
  std::cout << "[OK] Decoupled VME unpack + calibration finished -> " << outFile << std::endl;
}
