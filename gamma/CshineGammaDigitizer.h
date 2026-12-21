#ifndef CSHINEGAMMADIGITIZER_H
#define CSHINEGAMMADIGITIZER_H 1

#include "FairTask.h"

class TClonesArray;

class CshineGammaDigitizer : public FairTask {
 public:
  CshineGammaDigitizer(const char* name = "CshineGammaDigitizer");
  virtual ~CshineGammaDigitizer();

  // sigma(E)/E = sqrt((stochastic / sqrt(E_MeV))^2 + constTerm^2)
  void SetEnergyResolution(Double_t stochastic, Double_t constTerm) {
    fResStoch = stochastic;
    fResConst = constTerm;
  }
  void SetTimeResolutionNs(Double_t sigma) { fTimeSigmaNs = sigma; }
  void SetThresholdMeV(Double_t thr)       { fThrMeV = thr; }

  void SetVetoEnergyResolution(Double_t stochastic, Double_t constTerm) {
    fVetoResStoch = stochastic;
    fVetoResConst = constTerm;
  }
  void SetVetoTimeResolutionNs(Double_t sigma) { fVetoTimeSigmaNs = sigma; }
  void SetVetoThresholdMeV(Double_t thr)       { fVetoThrMeV = thr; }

  virtual InitStatus Init();
  virtual void Exec(Option_t* opt);

 private:
  TClonesArray* fPoints; //!
  TClonesArray* fDigis;  //!

  Double_t fResStoch;
  Double_t fResConst;
  Double_t fTimeSigmaNs;
  Double_t fThrMeV;

  Double_t fVetoResStoch;
  Double_t fVetoResConst;
  Double_t fVetoTimeSigmaNs;
  Double_t fVetoThrMeV;

  CshineGammaDigitizer(const CshineGammaDigitizer&);
  CshineGammaDigitizer& operator=(const CshineGammaDigitizer&);

  ClassDef(CshineGammaDigitizer, 2)
};

#endif
