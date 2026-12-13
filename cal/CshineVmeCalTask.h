#ifndef CSHINEVMECALTASK_H
#define CSHINEVMECALTASK_H 1

#include "FairTask.h"
#include "CshineVmeMapping.h"
#include "TString.h"

class TClonesArray;

// Decoupled calibration FairTask: transforms unpacked CshineVmeRawHit into
// calibrated detector Digis (E in MeV / MeVee, T in ns) using a per-run
// mapping + pedestal/gain calibration file.
class CshineVmeCalTask : public FairTask {
 public:
  CshineVmeCalTask(const char* name = "CshineVmeCalTask");
  virtual ~CshineVmeCalTask();

  void SetCalFile(const char* fileName) { fCalFileName = fileName; }
  void SetGammaLowESatThreshold(Int_t adcThr) { fGammaLowESatThr = adcThr; }
  void SetT0OffsetNs(Double_t offNs) { fT0OffsetNs = offNs; }

  virtual InitStatus Init();
  virtual void Exec(Option_t* opt);

 private:
  TString          fCalFileName;
  Int_t            fGammaLowESatThr;
  Double_t         fT0OffsetNs;
  CshineVmeMapping fMapping; //!

  TClonesArray* fRawHits;
  TClonesArray* fSsdDigis;
  TClonesArray* fGammaDigis;
  TClonesArray* fNeutronDigis;
  TClonesArray* fAuxDigis;

  CshineVmeCalTask(const CshineVmeCalTask&);
  CshineVmeCalTask& operator=(const CshineVmeCalTask&);

  ClassDef(CshineVmeCalTask, 1)
};

#endif
