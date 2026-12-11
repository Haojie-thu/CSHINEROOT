#ifndef CSHINERECOEVENT_H
#define CSHINERECOEVENT_H 1

#include "TObject.h"

// Reconstructed SSDT charged-particle candidate (shared interface for MC Digi and calibrated Data)
class CshineRecoTrack : public TObject {
 public:
  CshineRecoTrack();
  CshineRecoTrack(Int_t telID, Int_t stripL1, Int_t stripL2F, Int_t stripL2B, Int_t csiID,
                  Double_t eL1MeV, Double_t eL2MeV, Double_t eCsiMeV, Double_t timeNs);
  virtual ~CshineRecoTrack();

  Int_t    GetTelescopeID() const { return fTelID; }
  Int_t    GetStripL1()     const { return fStripL1; }
  Int_t    GetStripL2F()    const { return fStripL2F; }
  Int_t    GetStripL2B()    const { return fStripL2B; }
  Int_t    GetCsiID()       const { return fCsiID; }
  Double_t GetEL1MeV()      const { return fEL1MeV; }
  Double_t GetEL2MeV()      const { return fEL2MeV; }
  Double_t GetECsiMeV()     const { return fECsiMeV; }
  Double_t GetETotMeV()     const { return fEL1MeV + fEL2MeV + fECsiMeV; }
  Double_t GetTimeNs()      const { return fTimeNs; }

 private:
  Int_t    fTelID;
  Int_t    fStripL1;
  Int_t    fStripL2F;
  Int_t    fStripL2B;
  Int_t    fCsiID;
  Double_t fEL1MeV;
  Double_t fEL2MeV;
  Double_t fECsiMeV;
  Double_t fTimeNs;

  ClassDef(CshineRecoTrack, 1)
};

// Reconstructed Neutron candidate with relativistic TOF -> E_n and crosstalk flag
class CshineRecoNeutron : public TObject {
 public:
  CshineRecoNeutron();
  CshineRecoNeutron(Int_t wallID, Int_t unitID, Double_t lightMeVee,
                    Double_t tofNs, Double_t beta, Double_t energyMeV, Bool_t crosstalk);
  virtual ~CshineRecoNeutron();

  Int_t    GetWallID()      const { return fWallID; }
  Int_t    GetUnitID()      const { return fUnitID; }
  Double_t GetLightMeVee()  const { return fLightMeVee; }
  Double_t GetTofNs()       const { return fTofNs; }
  Double_t GetBeta()        const { return fBeta; }
  Double_t GetEnergyMeV()   const { return fEnergyMeV; }
  Bool_t   IsCrosstalk()    const { return fCrosstalk; }

 private:
  Int_t    fWallID;
  Int_t    fUnitID;
  Double_t fLightMeVee;
  Double_t fTofNs;
  Double_t fBeta;
  Double_t fEnergyMeV;
  Bool_t   fCrosstalk;

  ClassDef(CshineRecoNeutron, 1)
};

// Reconstructed Gamma cluster candidate in the EMC
class CshineRecoGamma : public TObject {
 public:
  CshineRecoGamma();
  CshineRecoGamma(Int_t seedCrystalID, Int_t clusterSize,
                  Double_t energyMeV, Double_t timeNs, Bool_t vetoed);
  virtual ~CshineRecoGamma();

  Int_t    GetSeedCrystalID() const { return fSeedCrystalID; }
  Int_t    GetClusterSize()   const { return fClusterSize; }
  Double_t GetEnergyMeV()     const { return fEnergyMeV; }
  Double_t GetTimeNs()        const { return fTimeNs; }
  Bool_t   IsVetoed()         const { return fVetoed; }

 private:
  Int_t    fSeedCrystalID;
  Int_t    fClusterSize;
  Double_t fEnergyMeV;
  Double_t fTimeNs;
  Bool_t   fVetoed;

  ClassDef(CshineRecoGamma, 1)
};

// Per-event reconstructed summary (multiplicity, T0 reference, true b when MC)
class CshineEventSummary : public TObject {
 public:
  CshineEventSummary();
  CshineEventSummary(Int_t multSsd, Int_t multNeutron, Int_t multGamma,
                     Int_t multT0, Int_t multMulti, Double_t t0TimeNs, Double_t trueB);
  virtual ~CshineEventSummary();

  Int_t    GetMultSsd()     const { return fMultSsd; }
  Int_t    GetMultNeutron() const { return fMultNeutron; }
  Int_t    GetMultGamma()   const { return fMultGamma; }
  Int_t    GetMultT0()      const { return fMultT0; }
  Int_t    GetMultMulti()   const { return fMultMulti; }
  Double_t GetT0TimeNs()    const { return fT0TimeNs; }
  Double_t GetTrueB()       const { return fTrueB; }

 private:
  Int_t    fMultSsd;
  Int_t    fMultNeutron;
  Int_t    fMultGamma;
  Int_t    fMultT0;
  Int_t    fMultMulti;
  Double_t fT0TimeNs;
  Double_t fTrueB;

  ClassDef(CshineEventSummary, 1)
};

#endif
