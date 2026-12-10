#ifndef CSHINEAUXDIGI_H
#define CSHINEAUXDIGI_H 1

#include "FairMultiLinkedData_Interface.h"

// Digi class for auxiliary trigger/timing/veto/multiplicity/LS channels
//   detType: 4=T0, 5=LS (liquid scintillator), 6=VETO, 7=MULTI
class CshineAuxDigi : public FairMultiLinkedData_Interface {
 public:
  CshineAuxDigi();
  CshineAuxDigi(Int_t detType, Int_t detID, Double_t energyMeV, Double_t timeNs,
                Int_t adc = -1, Int_t tdc = -1,
                Int_t fadcAmp = 0, Double_t fadcQShort = 0., Double_t fadcQLong = 0.);
  virtual ~CshineAuxDigi();

  Int_t    GetDetType()    const { return fDetType; }
  Int_t    GetDetID()      const { return fDetID; }
  Double_t GetEnergyMeV()  const { return fEnergyMeV; }
  Double_t GetTimeNs()     const { return fTimeNs; }
  Int_t    GetAdc()        const { return fAdc; }
  Int_t    GetTdc()        const { return fTdc; }
  Int_t    GetFadcAmp()    const { return fFadcAmp; }
  Double_t GetFadcQShort() const { return fFadcQShort; }
  Double_t GetFadcQLong()  const { return fFadcQLong; }
  Double_t GetPsdRatio()   const { return (fFadcQLong > 0.) ? (fFadcQShort / fFadcQLong) : 0.; }

  virtual void Print(const Option_t* opt = "") const;

 private:
  Int_t    fDetType;
  Int_t    fDetID;
  Double_t fEnergyMeV;
  Double_t fTimeNs;
  Int_t    fAdc;
  Int_t    fTdc;
  Int_t    fFadcAmp;
  Double_t fFadcQShort;
  Double_t fFadcQLong;

  ClassDef(CshineAuxDigi, 1)
};

#endif
