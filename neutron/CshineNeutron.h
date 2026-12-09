#ifndef CSHINENEUTRON_H
#define CSHINENEUTRON_H 1

#include "FairDetector.h"
#include "TLorentzVector.h"
#include <string>

class FairVolume;
class TClonesArray;

class CshineNeutron : public FairDetector {
 public:
  CshineNeutron();
  CshineNeutron(const char* name, Bool_t active);
  virtual ~CshineNeutron();

  void SetBirksConstant(Double_t kB_cmPerMeV) { fBirksConst = kB_cmPerMeV; }

  virtual void Initialize();
  virtual Bool_t ProcessHits(FairVolume* v = 0);
  virtual void Register();
  virtual TClonesArray* GetCollection(Int_t iColl) const;
  virtual void Reset();
  virtual void EndOfEvent() { Reset(); }
  virtual void ConstructGeometry();
  virtual Bool_t CheckIfSensitive(std::string name);

 private:
  Int_t          fTrackID;
  TLorentzVector fPos;
  TLorentzVector fMom;
  Double_t       fTime;
  Double_t       fLength;
  Double_t       fELoss;
  Double_t       fStepLen;
  Double_t       fLightYieldMeVee;
  Double_t       fBirksConst; // cm/MeV; default 0.0126 g/(cm2 MeV) / 1.03 g/cm3 = 0.012233 cm/MeV
  TClonesArray*  fPointCollection;

  CshineNeutron(const CshineNeutron&);
  CshineNeutron& operator=(const CshineNeutron&);

  ClassDef(CshineNeutron, 1)
};

#endif
