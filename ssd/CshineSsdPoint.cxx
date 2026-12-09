#include "CshineSsdPoint.h"
#include <iostream>

CshineSsdPoint::CshineSsdPoint()
  : FairMCPoint(), fTelescopeID(-1), fLayerID(-1), fSubID(-1), fStripF(-1), fStripB(-1), fPdgCode(0) {}

CshineSsdPoint::CshineSsdPoint(Int_t trackID, Int_t detID, Int_t telID, Int_t layerID,
                               Int_t subID, Int_t stripF, Int_t stripB, Int_t pdgCode,
                               TVector3 pos, TVector3 mom, Double_t tof, Double_t length, Double_t eLoss)
  : FairMCPoint(trackID, detID, pos, mom, tof, length, eLoss),
    fTelescopeID(telID), fLayerID(layerID), fSubID(subID),
    fStripF(stripF), fStripB(stripB), fPdgCode(pdgCode) {}

CshineSsdPoint::~CshineSsdPoint() {}

void CshineSsdPoint::Print(const Option_t*) const {
  std::cout << "CshineSsdPoint: Track=" << fTrackID
            << " Tel=" << fTelescopeID << " Layer=" << fLayerID
            << " Sub=" << fSubID << " StripF=" << fStripF << " StripB=" << fStripB
            << " PDG=" << fPdgCode << " ELoss=" << fELoss * 1000. << " MeV"
            << " Time=" << fTime * 1e9 << " ns" << std::endl;
}

ClassImp(CshineSsdPoint)
