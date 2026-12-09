#include "CshineNeutronDigi.h"
#include <iostream>

CshineNeutronDigi::CshineNeutronDigi()
  : FairMultiLinkedData_Interface(), fWallID(-1), fUnitID(-1),
    fEdepMeV(0.), fLightMeVee(0.), fTimeNs(0.), fAdc(0), fTdc(0) {}

CshineNeutronDigi::CshineNeutronDigi(Int_t wallID, Int_t unitID, Double_t edepMeV,
                                     Double_t lightMeVee, Double_t timeNs, Int_t adc, Int_t tdc)
  : FairMultiLinkedData_Interface(), fWallID(wallID), fUnitID(unitID),
    fEdepMeV(edepMeV), fLightMeVee(lightMeVee), fTimeNs(timeNs), fAdc(adc), fTdc(tdc) {}

CshineNeutronDigi::~CshineNeutronDigi() {}

void CshineNeutronDigi::Print(const Option_t*) const {
  std::cout << "CshineNeutronDigi: Wall=" << fWallID << " Unit=" << fUnitID
            << " Edep=" << fEdepMeV << " MeV Light=" << fLightMeVee << " MeVee"
            << " ToF=" << fTimeNs << " ns ADC=" << fAdc << " TDC=" << fTdc << std::endl;
}

ClassImp(CshineNeutronDigi)
