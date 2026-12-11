#ifndef CSHINET0MULTIDIGITIZER_H
#define CSHINET0MULTIDIGITIZER_H 1

#include "FairTask.h"

class TClonesArray;

class CshineT0MultiDigitizer : public FairTask {
 public:
  CshineT0MultiDigitizer(const char* name = "CshineT0MultiDigitizer");
  virtual ~CshineT0MultiDigitizer();

  void SetT0TimeResolutionNs(Double_t sigma)    { fT0TimeSigmaNs = sigma; }
  void SetMultiTimeResolutionNs(Double_t sigma) { fMultiTimeSigmaNs = sigma; }
  void SetT0ThresholdMeV(Double_t thr)          { fT0ThrMeV = thr; }
  void SetMultiThresholdMeV(Double_t thr)       { fMultiThrMeV = thr; }

  virtual InitStatus Init();
  virtual void Exec(Option_t* opt);

 private:
  TClonesArray* fPoints;
  TClonesArray* fDigis;

  Double_t fT0RelRes;
  Double_t fMultiRelRes;
  Double_t fT0TimeSigmaNs;
  Double_t fMultiTimeSigmaNs;
  Double_t fT0ThrMeV;
  Double_t fMultiThrMeV;

  CshineT0MultiDigitizer(const CshineT0MultiDigitizer&);
  CshineT0MultiDigitizer& operator=(const CshineT0MultiDigitizer&);

  ClassDef(CshineT0MultiDigitizer, 1)
};

#endif
