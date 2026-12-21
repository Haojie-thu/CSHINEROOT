#ifndef CSHINEGAMMADIGI_H
#define CSHINEGAMMADIGI_H 1

#include "FairMultiLinkedData_Interface.h"

class CshineGammaDigi : public FairMultiLinkedData_Interface {
 public:
  CshineGammaDigi();
  CshineGammaDigi(Int_t crystalID, Double_t energyMeV, Double_t timeNs,
                  Int_t adc = 0, Int_t tdc = 0, Int_t subType = 0);
  virtual ~CshineGammaDigi();

  Int_t    GetCrystalID() const { return fCrystalID; }
  Double_t GetEnergyMeV() const { return fEnergyMeV; }
  Double_t GetTimeNs()    const { return fTimeNs; }
  Int_t    GetAdc()       const { return fAdc; }
  Int_t    GetTdc()       const { return fTdc; }
  Int_t    GetSubType()   const { return fSubType; } // 0=CsI crystal, 1=plastic veto paddle
  Bool_t   IsVeto()       const { return fSubType == 1; }

  virtual void Print(const Option_t* opt = "") const;

 private:
  Int_t    fCrystalID;
  Double_t fEnergyMeV;
  Double_t fTimeNs;
  Int_t    fAdc;
  Int_t    fTdc;
  Int_t    fSubType; // 0=CsI crystal, 1=anti-coincidence veto paddle

  ClassDef(CshineGammaDigi, 2)
};

#endif
