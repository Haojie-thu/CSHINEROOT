#ifndef CSHINESSD_H
#define CSHINESSD_H 1

#include "FairDetector.h"
#include "TLorentzVector.h"
#include <string>

class CshineSsdPoint;
class FairVolume;
class TClonesArray;

class CshineSsd : public FairDetector {
 public:
  CshineSsd();
  CshineSsd(const char* name, Bool_t active);
  virtual ~CshineSsd();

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
  Int_t          fVolumeID;
  TLorentzVector fPos;
  TLorentzVector fMom;
  Double_t       fTime;
  Double_t       fLength;
  Double_t       fELoss;
  Double_t       fLocalXSum; //! energy-weighted local X accumulator
  Double_t       fLocalYSum; //! energy-weighted local Y accumulator
  TClonesArray*  fPointCollection;

  CshineSsd(const CshineSsd&);
  CshineSsd& operator=(const CshineSsd&);

  ClassDef(CshineSsd, 2)
};

#endif
