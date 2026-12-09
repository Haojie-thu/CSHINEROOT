#include "CshineSsdDigi.h"
#include <iostream>

CshineSsdDigi::CshineSsdDigi()
  : FairMultiLinkedData_Interface(), fTelescopeID(-1), fLayerID(-1), fChannelID(-1),
    fEnergyMeV(0.), fTimeNs(0.), fAdc(0), fTdc(0) {}

CshineSsdDigi::CshineSsdDigi(Int_t telID, Int_t layerID, Int_t chID,
                             Double_t energyMeV, Double_t timeNs, Int_t adc, Int_t tdc)
  : FairMultiLinkedData_Interface(), fTelescopeID(telID), fLayerID(layerID), fChannelID(chID),
    fEnergyMeV(energyMeV), fTimeNs(timeNs), fAdc(adc), fTdc(tdc) {}

CshineSsdDigi::~CshineSsdDigi() {}

void CshineSsdDigi::Print(const Option_t*) const {
  std::cout << "CshineSsdDigi: Tel=" << fTelescopeID << " Layer=" << fLayerID
            << " Ch=" << fChannelID << " E=" << fEnergyMeV << " MeV"
            << " T=" << fTimeNs << " ns ADC=" << fAdc << " TDC=" << fTdc << std::endl;
}

ClassImp(CshineSsdDigi)
