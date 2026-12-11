// Unified downstream reconstruction macro (works identically on MC Digi or calibrated Data Digi)
void run_reco(TString inFile  = "build/imqmd_digi.root",
              TString outFile = "build/imqmd_reco.root",
              Double_t neutronDistCm = 114.0) {
  FairRunAna* run = new FairRunAna();
  FairFileSource* source = new FairFileSource(inFile);
  run->SetSource(source);
  run->SetSink(new FairRootFileSink(outFile));

  CshineRecoTask* reco = new CshineRecoTask();
  reco->SetNeutronFlightPathCm(neutronDistCm);
  run->AddTask(reco);

  run->Init();
  run->Run(0, 0);
  std::cout << "[OK] Reconstruction finished -> " << outFile << std::endl;
}
