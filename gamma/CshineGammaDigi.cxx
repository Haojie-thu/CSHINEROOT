#include "CshineGammaDigi.h"
#include <iostream>

CshineGammaDigi::CshineGammaDigi()
  : FairMultiLinkedData_Interface(), fCrystalID(-1), fEnergyMeV(0.), fTimeNs(0.), fAdc(0), fTdc(0), fSubType(0) {}

CshineGammaDigi::CshineGammaDigi(Int_t crystalID, Double_t energyMeV, Double_t timeNs,
                                 Int_t adc, Int_t tdc, Int_t subType)
  : FairMultiLinkedData_Interface(), fCrystalID(crystalID), fEnergyMeV(energyMeV),
    fTimeNs(timeNs), fAdc(adc), fTdc(tdc), fSubType(subType) {}

CshineGammaDigi::~CshineGammaDigi() {}

void CshineGammaDigi::Print(const Option_t*) const {
  std::cout << "CshineGammaDigi: " << (fSubType == 1 ? "Veto=" : "Crystal=") << fCrystalID
            << " E=" << fEnergyMeV << " MeV T=" << fTimeNs << " ns"
            << " ADC=" << fAdc << " TDC=" << fTdc << std::endl;
}

ClassImp(CshineGammaDigi)
