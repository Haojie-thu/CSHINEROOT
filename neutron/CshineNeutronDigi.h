#ifndef CSHINENEUTRONDIGI_H
#define CSHINENEUTRONDIGI_H 1

#include "FairMultiLinkedData_Interface.h"

class CshineNeutronDigi : public FairMultiLinkedData_Interface {
 public:
  CshineNeutronDigi();
  CshineNeutronDigi(Int_t wallID, Int_t unitID, Double_t edepMeV,
                    Double_t lightMeVee, Double_t timeNs, Int_t adc = 0, Int_t tdc = 0);
  virtual ~CshineNeutronDigi();

  Int_t    GetWallID()     const { return fWallID; }
  Int_t    GetUnitID()     const { return fUnitID; }
  Double_t GetEdepMeV()    const { return fEdepMeV; }
  Double_t GetLightMeVee() const { return fLightMeVee; }
  Double_t GetTimeNs()     const { return fTimeNs; }
  Int_t    GetAdc()        const { return fAdc; }
  Int_t    GetTdc()        const { return fTdc; }

  virtual void Print(const Option_t* opt = "") const;

 private:
  Int_t    fWallID;
  Int_t    fUnitID;
  Double_t fEdepMeV;
  Double_t fLightMeVee;
  Double_t fTimeNs;
  Int_t    fAdc;
  Int_t    fTdc;

  ClassDef(CshineNeutronDigi, 1)
};

#endif
