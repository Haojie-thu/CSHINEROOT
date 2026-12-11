#ifndef CSHINET0MULTIDIGI_H
#define CSHINET0MULTIDIGI_H 1

#include "FairMultiLinkedData_Interface.h"

class CshineT0MultiDigi : public FairMultiLinkedData_Interface {
 public:
  CshineT0MultiDigi();
  CshineT0MultiDigi(Int_t subType, Int_t unitID, Double_t energyMeV, Double_t timeNs,
                    Int_t adc = 0, Int_t tdc = 0);
  virtual ~CshineT0MultiDigi();

  Int_t    GetSubType()   const { return fSubType; } // 0 = T0 (BaF2), 1 = Multiplicity
  Int_t    GetUnitID()    const { return fUnitID; }
  Double_t GetEnergyMeV() const { return fEnergyMeV; }
  Double_t GetTimeNs()    const { return fTimeNs; }
  Int_t    GetAdc()       const { return fAdc; }
  Int_t    GetTdc()       const { return fTdc; }

  virtual void Print(const Option_t* opt = "") const;

 private:
  Int_t    fSubType;
  Int_t    fUnitID;
  Double_t fEnergyMeV;
  Double_t fTimeNs;
  Int_t    fAdc;
  Int_t    fTdc;

  ClassDef(CshineT0MultiDigi, 1)
};

#endif
