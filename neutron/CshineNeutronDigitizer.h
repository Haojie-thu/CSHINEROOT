#ifndef CSHINENEUTRONDIGITIZER_H
#define CSHINENEUTRONDIGITIZER_H 1

#include "FairTask.h"

class TClonesArray;

class CshineNeutronDigitizer : public FairTask {
 public:
  CshineNeutronDigitizer(const char* name = "CshineNeutronDigitizer");
  virtual ~CshineNeutronDigitizer();

  void SetLightScale(Double_t scale) { fLightScale = scale; }
  // sigma(L)/L = sqrt((stoch / sqrt(L_MeVee))^2 + constTerm^2)
  void SetLightResolution(Double_t stoch, Double_t constTerm) {
    fLightResStoch = stoch;
    fLightResConst = constTerm;
  }
  void SetTimeResolutionNs(Double_t sigma) { fTimeSigmaNs = sigma; }
  void SetThresholdMeVee(Double_t thr)     { fThrMeVee = thr; }

  virtual InitStatus Init();
  virtual void Exec(Option_t* opt);

 private:
  TClonesArray* fPoints;
  TClonesArray* fDigis;

  Double_t fLightScale;
  Double_t fLightResStoch;
  Double_t fLightResConst;
  Double_t fTimeSigmaNs;
  Double_t fThrMeVee;

  CshineNeutronDigitizer(const CshineNeutronDigitizer&);
  CshineNeutronDigitizer& operator=(const CshineNeutronDigitizer&);

  ClassDef(CshineNeutronDigitizer, 1)
};

#endif
