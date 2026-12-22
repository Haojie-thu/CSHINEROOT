#ifndef CSHINERECOTASK_H
#define CSHINERECOTASK_H 1

#include "FairTask.h"

class TClonesArray;
class FairMCEventHeader;

// Unified downstream reconstruction FairTask consuming either MC Digis or calibrated
// experimental Data Digis identically, producing CshineRecoTrack, CshineRecoNeutron,
// CshineRecoGamma, and CshineEventSummary branches.
class CshineRecoTask : public FairTask {
 public:
  CshineRecoTask(const char* name = "CshineRecoTask");
  virtual ~CshineRecoTask();

  void SetNeutronFlightPathCm(Double_t distCm) { fNeutronFlightPathCm = distCm; }
  void SetCrosstalkTimeWindowNs(Double_t dtNs) { fCrosstalkDtNs = dtNs; }
  void SetT0FlightTimeNs(Double_t t0FlightNs)  { fT0FlightTimeNs = t0FlightNs; }
  void SetRequireT0(Bool_t req = kTRUE)        { fRequireT0 = req; }
  void SetGammaFlashWindowNs(Double_t winNs)   { fGammaFlashWindowNs = winNs; }
  void SetNeutronBetaMax(Double_t betaMax)     { fNeutronBetaMax = betaMax; }
  void SetUseV2024SsdLayout(Bool_t v2024 = kTRUE) { fUseV2024SsdLayout = v2024; }

  virtual InitStatus Init() override;
  virtual void Exec(Option_t* opt) override;

 private:
  Double_t fNeutronFlightPathCm;
  Double_t fCrosstalkDtNs;
  Double_t fT0FlightTimeNs;     // prompt T0 flight time (R_T0 / c ~ 0.600 ns at 18 cm)
  Bool_t   fRequireT0;          // if true, leave TOF=-9999 when multT0==0 instead of t0=0 fallback
  Double_t fGammaFlashWindowNs; // prompt gamma-flash TOF margin above L/c [ns]
  Double_t fNeutronBetaMax;     // upper beta cut for valid Fermi-energy neutrons
  Bool_t   fUseV2024SsdLayout;  // true = 2024 8-SSDT layout (SSDT 1-6 + 7@90 + 8@-70); false = 12-SSDT symmetric

  FairMCEventHeader* fMcHeader;
  TClonesArray* fSsdDigis;
  TClonesArray* fGammaDigis;
  TClonesArray* fNeutronDigis;
  TClonesArray* fT0MultiDigis; // from MC (CshineT0MultiDigi)
  TClonesArray* fAuxDigis;     // from Data (CshineAuxDigi)

  TClonesArray* fRecoTracks;
  TClonesArray* fRecoNeutrons;
  TClonesArray* fRecoGammas;
  TClonesArray* fEventSummary;

  CshineRecoTask(const CshineRecoTask&);
  CshineRecoTask& operator=(const CshineRecoTask&);

  ClassDef(CshineRecoTask, 2)
};

#endif
