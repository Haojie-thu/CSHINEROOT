#include "CshineAuxDigi.h"
#include <iostream>

CshineAuxDigi::CshineAuxDigi()
  : FairMultiLinkedData_Interface(),
    fDetType(0), fDetID(-1), fEnergyMeV(0.), fTimeNs(-9999.),
    fAdc(-1), fTdc(-1), fFadcAmp(0), fFadcQShort(0.), fFadcQLong(0.) {}

CshineAuxDigi::CshineAuxDigi(Int_t detType, Int_t detID, Double_t energyMeV, Double_t timeNs,
                             Int_t adc, Int_t tdc,
                             Int_t fadcAmp, Double_t fadcQShort, Double_t fadcQLong)
  : FairMultiLinkedData_Interface(),
    fDetType(detType), fDetID(detID), fEnergyMeV(energyMeV), fTimeNs(timeNs),
    fAdc(adc), fTdc(tdc), fFadcAmp(fadcAmp), fFadcQShort(fadcQShort), fFadcQLong(fadcQLong) {}

CshineAuxDigi::~CshineAuxDigi() {}

void CshineAuxDigi::Print(const Option_t*) const {
  std::cout << "CshineAuxDigi: Type=" << fDetType << " ID=" << fDetID
            << " E=" << fEnergyMeV << " T=" << fTimeNs << " ns"
            << " ADC=" << fAdc << " TDC=" << fTdc
            << " FADC(amp=" << fFadcAmp << ", Qs=" << fFadcQShort
            << ", Ql=" << fFadcQLong << ")" << std::endl;
}

ClassImp(CshineAuxDigi)
