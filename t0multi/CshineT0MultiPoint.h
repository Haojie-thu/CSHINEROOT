#ifndef CSHINET0MULTIPOINT_H
#define CSHINET0MULTIPOINT_H 1

#include "FairMCPoint.h"
#include "TVector3.h"

class CshineT0MultiPoint : public FairMCPoint {
 public:
  CshineT0MultiPoint();
  CshineT0MultiPoint(Int_t trackID, Int_t detID, Int_t subType, Int_t unitID, Int_t pdgCode,
                     TVector3 pos, TVector3 mom, Double_t tof, Double_t length, Double_t eLoss);
  virtual ~CshineT0MultiPoint();

  Int_t GetSubType() const { return fSubType; } // 0 = T0 (BaF2), 1 = Multiplicity (SiPM scint)
  Int_t GetUnitID()  const { return fUnitID; }
  Int_t GetPdgCode() const { return fPdgCode; }

  virtual void Print(const Option_t* opt = "") const;

 private:
  Int_t fSubType;
  Int_t fUnitID;
  Int_t fPdgCode;

  ClassDef(CshineT0MultiPoint, 1)
};

#endif
