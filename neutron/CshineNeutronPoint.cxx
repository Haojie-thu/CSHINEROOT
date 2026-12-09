#include "CshineNeutronPoint.h"
#include <iostream>

CshineNeutronPoint::CshineNeutronPoint()
  : FairMCPoint(), fWallID(-1), fUnitID(-1), fPdgCode(0), fCharge(0.), fStepLength(0.), fLightYieldMeVee(0.) {}

CshineNeutronPoint::CshineNeutronPoint(Int_t trackID, Int_t detID, Int_t wallID, Int_t unitID,
                                       Int_t pdgCode, Double_t charge, Double_t stepLen, Double_t lightYieldMeVee,
                                       TVector3 pos, TVector3 mom, Double_t tof, Double_t length, Double_t eLoss)
  : FairMCPoint(trackID, detID, pos, mom, tof, length, eLoss),
    fWallID(wallID), fUnitID(unitID), fPdgCode(pdgCode), fCharge(charge),
    fStepLength(stepLen), fLightYieldMeVee(lightYieldMeVee) {}

CshineNeutronPoint::~CshineNeutronPoint() {}

void CshineNeutronPoint::Print(const Option_t*) const {
  std::cout << "CshineNeutronPoint: Track=" << fTrackID
            << " Wall=" << fWallID << " Unit=" << fUnitID << " PDG=" << fPdgCode
            << " ELoss=" << fELoss * 1000. << " MeV"
            << " Light=" << fLightYieldMeVee << " MeVee"
            << " Time=" << fTime * 1e9 << " ns" << std::endl;
}

ClassImp(CshineNeutronPoint)
