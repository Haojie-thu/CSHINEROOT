#include "CshineGammaPoint.h"
#include <iostream>

CshineGammaPoint::CshineGammaPoint()
  : FairMCPoint(), fCrystalID(-1), fPdgCode(0) {}

CshineGammaPoint::CshineGammaPoint(Int_t trackID, Int_t detID, Int_t crystalID, Int_t pdgCode,
                                   TVector3 pos, TVector3 mom, Double_t tof, Double_t length, Double_t eLoss)
  : FairMCPoint(trackID, detID, pos, mom, tof, length, eLoss),
    fCrystalID(crystalID), fPdgCode(pdgCode) {}

CshineGammaPoint::~CshineGammaPoint() {}

void CshineGammaPoint::Print(const Option_t*) const {
  std::cout << "CshineGammaPoint: Track=" << fTrackID
            << " Crystal=" << fCrystalID << " PDG=" << fPdgCode
            << " ELoss=" << fELoss * 1000. << " MeV"
            << " Time=" << fTime * 1e9 << " ns" << std::endl;
}

ClassImp(CshineGammaPoint)
