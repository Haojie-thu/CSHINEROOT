#ifndef CSHINESSDDIGITIZER_H
#define CSHINESSDDIGITIZER_H 1

#include "FairTask.h"

class TClonesArray;

class CshineSsdDigitizer : public FairTask {
 public:
  CshineSsdDigitizer(const char* name = "CshineSsdDigitizer");
  virtual ~CshineSsdDigitizer();

  void SetSiResolutionMeV(Double_t sigma)  { fSiSigmaMeV = sigma; }
  void SetCsIRelResolution(Double_t rel)   { fCsIRelRes  = rel; }
  void SetTimeResolutionNs(Double_t sigma) { fTimeSigmaNs = sigma; }
  void SetSiThresholdMeV(Double_t thr)     { fSiThrMeV   = thr; }
  void SetCsIThresholdMeV(Double_t thr)    { fCsIThrMeV  = thr; }

  virtual InitStatus Init();
  virtual void Exec(Option_t* opt);

 private:
  TClonesArray* fPoints;
  TClonesArray* fDigis;

  Double_t fSiSigmaMeV;
  Double_t fCsIRelRes;
  Double_t fTimeSigmaNs;
  Double_t fSiThrMeV;
  Double_t fCsIThrMeV;

  CshineSsdDigitizer(const CshineSsdDigitizer&);
  CshineSsdDigitizer& operator=(const CshineSsdDigitizer&);

  ClassDef(CshineSsdDigitizer, 1)
};

#endif
