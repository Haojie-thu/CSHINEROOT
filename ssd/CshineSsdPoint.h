#ifndef CSHINESSDPOINT_H
#define CSHINESSDPOINT_H 1

#include "FairMCPoint.h"
#include "TVector3.h"

class CshineSsdPoint : public FairMCPoint {
 public:
  CshineSsdPoint();
  CshineSsdPoint(Int_t trackID, Int_t detID, Int_t telID, Int_t layerID,
                 Int_t subID, Int_t stripF, Int_t stripB, Int_t pdgCode,
                 TVector3 pos, TVector3 mom, Double_t tof, Double_t length, Double_t eLoss);
  virtual ~CshineSsdPoint();

  Int_t GetTelescopeID() const { return fTelescopeID; }
  Int_t GetLayerID()     const { return fLayerID; }
  Int_t GetSubID()       const { return fSubID; }
  Int_t GetStripF()      const { return fStripF; }
  Int_t GetStripB()      const { return fStripB; }
  Int_t GetPdgCode()     const { return fPdgCode; }

  virtual void Print(const Option_t* opt = "") const;

 private:
  Int_t fTelescopeID; // 0..11
  Int_t fLayerID;     // 1=L1 Si, 2=L2 DSSD, 3=L3 CsI
  Int_t fSubID;       // 0..15 (Si strip) or 0..8 (CsI)
  Int_t fStripF;      // 0..15 front strip
  Int_t fStripB;      // 0..15 back strip (-1 for L1/CsI)
  Int_t fPdgCode;

  ClassDef(CshineSsdPoint, 2)
};

#endif
