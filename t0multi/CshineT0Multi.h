#ifndef CSHINET0MULTI_H
#define CSHINET0MULTI_H 1

#include "FairDetector.h"
#include "TLorentzVector.h"
#include <string>

class FairVolume;
class TClonesArray;

class CshineT0Multi : public FairDetector {
 public:
  CshineT0Multi();
  CshineT0Multi(const char* name, Bool_t active);
  virtual ~CshineT0Multi();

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

  CshineT0Multi(const CshineT0Multi&);
  CshineT0Multi& operator=(const CshineT0Multi&);

  ClassDef(CshineT0Multi, 1)
};

#endif
