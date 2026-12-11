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

  virtual InitStatus Init();
  virtual void Exec(Option_t* opt);

 private:
  Double_t fNeutronFlightPathCm;
  Double_t fCrosstalkDtNs;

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

  ClassDef(CshineRecoTask, 1)
};

#endif
