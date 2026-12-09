#ifndef CSHINESSDDIGI_H
#define CSHINESSDDIGI_H 1

#include "FairMultiLinkedData_Interface.h"

class CshineSsdDigi : public FairMultiLinkedData_Interface {
 public:
  CshineSsdDigi();
  CshineSsdDigi(Int_t telID, Int_t layerID, Int_t chID,
                Double_t energyMeV, Double_t timeNs, Int_t adc = 0, Int_t tdc = 0);
  virtual ~CshineSsdDigi();

  Int_t    GetTelescopeID() const { return fTelescopeID; }
  Int_t    GetLayerID()     const { return fLayerID; }     // 1=L1, 2=L2F, 3=L2B, 4=CsI
  Int_t    GetChannelID()   const { return fChannelID; }   // 0..15 (Si strip) or 0..8 (CsI)
  Double_t GetEnergyMeV()   const { return fEnergyMeV; }
  Double_t GetTimeNs()      const { return fTimeNs; }
  Int_t    GetAdc()         const { return fAdc; }
  Int_t    GetTdc()         const { return fTdc; }

  void SetAdc(Int_t adc) { fAdc = adc; }
  void SetTdc(Int_t tdc) { fTdc = tdc; }

  virtual void Print(const Option_t* opt = "") const;

 private:
  Int_t    fTelescopeID;
  Int_t    fLayerID;
  Int_t    fChannelID;
  Double_t fEnergyMeV;
  Double_t fTimeNs;
  Int_t    fAdc;
  Int_t    fTdc;

  ClassDef(CshineSsdDigi, 1)
};

#endif
