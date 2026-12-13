#ifndef CSHINEVMERAWHIT_H
#define CSHINEVMERAWHIT_H 1

#include "TObject.h"

class CshineVmeRawHit : public TObject {
 public:
  CshineVmeRawHit();
  CshineVmeRawHit(UInt_t evtCnt, Int_t crate, Int_t geo, Int_t modType,
                  Int_t ch, Int_t val, Bool_t underflow = kFALSE, Bool_t overflow = kFALSE,
                  Double_t qShort = 0., Double_t qLong = 0.);
  virtual ~CshineVmeRawHit();

  UInt_t GetEventCounter() const { return fEventCounter; }
  Int_t  GetCrateID()      const { return fCrateID; }
  Int_t  GetGeo()          const { return fGeo; }
  Int_t  GetModuleType()   const { return fModuleType; } // 0=V785(ADC), 1=V775(TDC32), 2=V775N(TDC16)
  Int_t  GetChannel()      const { return fChannel; }
  Int_t  GetValue()        const { return fValue; }
  Bool_t   IsUnderflow()   const { return fUnderflow; }
  Bool_t   IsOverflow()    const { return fOverflow; }
  Double_t GetQShort()     const { return fQShort; }
  Double_t GetQLong()      const { return fQLong; }

  virtual void Print(const Option_t* opt = "") const;

 private:
  UInt_t fEventCounter;
  Int_t  fCrateID;
  Int_t  fGeo;
  Int_t  fModuleType;
  Int_t  fChannel;
  Int_t  fValue;
  Bool_t   fUnderflow;
  Bool_t   fOverflow;
  Double_t fQShort;
  Double_t fQLong;

  ClassDef(CshineVmeRawHit, 2)
};

#endif
