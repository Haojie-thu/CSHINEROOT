#include "CshineT0MultiDigi.h"
#include <iostream>

CshineT0MultiDigi::CshineT0MultiDigi()
  : FairMultiLinkedData_Interface(),
    fSubType(0), fUnitID(-1), fEnergyMeV(0.), fTimeNs(0.), fAdc(0), fTdc(0) {}

CshineT0MultiDigi::CshineT0MultiDigi(Int_t subType, Int_t unitID, Double_t energyMeV,
                                     Double_t timeNs, Int_t adc, Int_t tdc)
  : FairMultiLinkedData_Interface(),
    fSubType(subType), fUnitID(unitID), fEnergyMeV(energyMeV), fTimeNs(timeNs),
    fAdc(adc), fTdc(tdc) {}

CshineT0MultiDigi::~CshineT0MultiDigi() {}

void CshineT0MultiDigi::Print(const Option_t*) const {
  std::cout << "CshineT0MultiDigi: " << (fSubType == 0 ? "T0" : "MULTI")
            << " Unit=" << fUnitID << " E=" << fEnergyMeV << " MeV T=" << fTimeNs << " ns"
            << " ADC=" << fAdc << " TDC=" << fTdc << std::endl;
}

ClassImp(CshineT0MultiDigi)
