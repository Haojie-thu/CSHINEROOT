#ifndef CSHINEGAMMAPOINT_H
#define CSHINEGAMMAPOINT_H 1

#include "FairMCPoint.h"
#include "TVector3.h"

class CshineGammaPoint : public FairMCPoint {
 public:
  CshineGammaPoint();
  CshineGammaPoint(Int_t trackID, Int_t detID, Int_t crystalID, Int_t pdgCode,
                   TVector3 pos, TVector3 mom, Double_t tof, Double_t length, Double_t eLoss,
                   Int_t subType = 0);
  virtual ~CshineGammaPoint();

  Int_t  GetCrystalID() const { return fCrystalID; }
  Int_t  GetPdgCode()   const { return fPdgCode; }
  Int_t  GetSubType()   const { return fSubType; } // 0=CsI crystal, 1=plastic veto paddle
  Bool_t IsVeto()       const { return fSubType == 1; }

  virtual void Print(const Option_t* opt = "") const;

 private:
  Int_t fCrystalID; // 0..15 in CsI EMC, or 0..2 for veto paddles when fSubType==1
  Int_t fPdgCode;
  Int_t fSubType;   // 0=CsI crystal, 1=anti-coincidence veto paddle

  ClassDef(CshineGammaPoint, 2)
};

#endif
