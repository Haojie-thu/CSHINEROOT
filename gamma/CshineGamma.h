#ifndef CSHINEGAMMA_H
#define CSHINEGAMMA_H 1

#include "FairDetector.h"
#include "TLorentzVector.h"
#include <string>

class FairVolume;
class TClonesArray;

class CshineGamma : public FairDetector {
 public:
  CshineGamma();
  CshineGamma(const char* name, Bool_t active);
  virtual ~CshineGamma();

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
  TClonesArray*  fPointCollection;

  CshineGamma(const CshineGamma&);
  CshineGamma& operator=(const CshineGamma&);

  ClassDef(CshineGamma, 1)
};

#endif
