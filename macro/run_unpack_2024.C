// Unpack 2024 RIBLL1 CSHINE raw VME binary file into FairRoot ROOT tree
//   nEvents < 0 : unpack all events until EOF
//   nEvents > 0 : unpack first nEvents events
void run_unpack_2024(TString rawFile = "build/sample_2024.vme",
                     TString mapFile = "par/mapping_2024.txt",
                     TString outFile = "build/test_unpack.root",
                     Int_t nEvents = -1) {
  FairRunOnline* run = new FairRunOnline();
  CshineVmeSource* source = new CshineVmeSource(rawFile.Data(), mapFile.Data());
  run->SetSource(source);
  run->SetSink(new FairRootFileSink(outFile));

  run->Init();
  if (nEvents < 0) run->Run(-1, 0);
  else             run->Run(0, nEvents);
  std::cout << "[OK] Unpacking finished -> " << outFile << std::endl;
}
