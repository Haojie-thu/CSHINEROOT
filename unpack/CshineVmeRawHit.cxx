#include "CshineVmeRawHit.h"
#include <iostream>

CshineVmeRawHit::CshineVmeRawHit()
  : TObject(), fEventCounter(0), fCrateID(-1), fGeo(-1), fModuleType(0),
    fChannel(-1), fValue(0), fUnderflow(kFALSE), fOverflow(kFALSE),
    fQShort(0.), fQLong(0.) {}

CshineVmeRawHit::CshineVmeRawHit(UInt_t evtCnt, Int_t crate, Int_t geo, Int_t modType,
                                 Int_t ch, Int_t val, Bool_t underflow, Bool_t overflow,
                                 Double_t qShort, Double_t qLong)
  : TObject(), fEventCounter(evtCnt), fCrateID(crate), fGeo(geo), fModuleType(modType),
    fChannel(ch), fValue(val), fUnderflow(underflow), fOverflow(overflow),
    fQShort(qShort), fQLong(qLong) {}

CshineVmeRawHit::~CshineVmeRawHit() {}

void CshineVmeRawHit::Print(const Option_t*) const {
  std::cout << "CshineVmeRawHit: Evt=" << fEventCounter
            << " Crate=" << fCrateID << " Geo=" << fGeo
            << " Type=" << fModuleType << " Ch=" << fChannel
            << " Val=" << fValue << " (UN=" << fUnderflow << ", OV=" << fOverflow << ")" << std::endl;
}

ClassImp(CshineVmeRawHit)
