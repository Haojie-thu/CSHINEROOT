#include "CshineT0MultiPoint.h"
#include <iostream>

CshineT0MultiPoint::CshineT0MultiPoint()
  : FairMCPoint(), fSubType(0), fUnitID(-1), fPdgCode(0) {}

CshineT0MultiPoint::CshineT0MultiPoint(Int_t trackID, Int_t detID, Int_t subType, Int_t unitID,
                                       Int_t pdgCode, TVector3 pos, TVector3 mom,
                                       Double_t tof, Double_t length, Double_t eLoss)
  : FairMCPoint(trackID, detID, pos, mom, tof, length, eLoss),
    fSubType(subType), fUnitID(unitID), fPdgCode(pdgCode) {}

CshineT0MultiPoint::~CshineT0MultiPoint() {}

void CshineT0MultiPoint::Print(const Option_t*) const {
  std::cout << "CshineT0MultiPoint: " << (fSubType == 0 ? "T0" : "MULTI")
            << " Unit=" << fUnitID << " PDG=" << fPdgCode
            << " Edep=" << fELoss * 1000. << " MeV T=" << fTime * 1e9 << " ns" << std::endl;
}

ClassImp(CshineT0MultiPoint)
