#ifndef CSHINEGAMMAPOINT_H
#define CSHINEGAMMAPOINT_H 1

#include "FairMCPoint.h"
#include "TVector3.h"

class CshineGammaPoint : public FairMCPoint {
 public:
  CshineGammaPoint();
  CshineGammaPoint(Int_t trackID, Int_t detID, Int_t crystalID, Int_t pdgCode,
                   TVector3 pos, TVector3 mom, Double_t tof, Double_t length, Double_t eLoss);
  virtual ~CshineGammaPoint();

  Int_t GetCrystalID() const { return fCrystalID; }
  Int_t GetPdgCode()   const { return fPdgCode; }

  virtual void Print(const Option_t* opt = "") const;

 private:
  Int_t fCrystalID; // 0..15 in 4x4 EMC
  Int_t fPdgCode;

  ClassDef(CshineGammaPoint, 1)
};

#endif
