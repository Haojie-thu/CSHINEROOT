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
  // Electronics ADC saturation ceiling [MeVee] (<= 0 disables) and TDC gate [ns] (max <= min disables)
  void SetMaxLightMeVee(Double_t maxMeVee) { fMaxLightMeVee = maxMeVee; }
  void SetTimeWindowNs(Double_t minNs, Double_t maxNs) {
    fTdcMinNs = minNs;
    fTdcMaxNs = maxNs;
  }
  void SetPileupGateNs(Double_t gateNs)    { fPileupGateNs = gateNs; }
  void SetBarGeometry(Double_t backRadiusCm, Double_t depthCm = 15.0, Double_t refIdx = 1.58) {
    fBarBackRadiusCm = backRadiusCm;
    fBarDepthCm      = depthCm;
    fRefractiveIndex = refIdx;
  }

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
  Double_t fMaxLightMeVee;
  Double_t fTdcMinNs;
  Double_t fTdcMaxNs;
  Double_t fPileupGateNs;    // pulse integration gate separating prompt gamma from later neutron
  Double_t fBarBackRadiusCm; // spherical radius to rear PMT face (221.4 + 7.5 cm for 15 cm wall)
  Double_t fBarDepthCm;      // scintillator bar depth along radial direction [cm]
  Double_t fRefractiveIndex; // EJ-200 PVT refractive index (~1.58)

  CshineNeutronDigitizer(const CshineNeutronDigitizer&);
  CshineNeutronDigitizer& operator=(const CshineNeutronDigitizer&);

  ClassDef(CshineNeutronDigitizer, 3)
};

#endif
