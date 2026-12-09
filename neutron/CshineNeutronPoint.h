#ifndef CSHINENEUTRONPOINT_H
#define CSHINENEUTRONPOINT_H 1

#include "FairMCPoint.h"
#include "TVector3.h"

class CshineNeutronPoint : public FairMCPoint {
 public:
  CshineNeutronPoint();
  CshineNeutronPoint(Int_t trackID, Int_t detID, Int_t wallID, Int_t unitID,
                     Int_t pdgCode, Double_t charge, Double_t stepLen, Double_t lightYieldMeVee,
                     TVector3 pos, TVector3 mom, Double_t tof, Double_t length, Double_t eLoss);
  virtual ~CshineNeutronPoint();

  Int_t    GetWallID()     const { return fWallID; }
  Int_t    GetUnitID()     const { return fUnitID; }
  Int_t    GetPdgCode()    const { return fPdgCode; }
  Double_t GetCharge()     const { return fCharge; }
  Double_t GetStepLength() const { return fStepLength; }
  Double_t GetLightYield() const { return fLightYieldMeVee; } // Birks-quenched MeVee

  virtual void Print(const Option_t* opt = "") const;

 private:
  Int_t    fWallID;          // 0..2
  Int_t    fUnitID;          // 0..59
  Int_t    fPdgCode;
  Double_t fCharge;
  Double_t fStepLength;      // cm inside scintillator
  Double_t fLightYieldMeVee; // Birks-quenched electron-equivalent light output (MeVee)

  ClassDef(CshineNeutronPoint, 1)
};

#endif
