#include "CshineT0MultiDigitizer.h"
#include "CshineT0MultiPoint.h"
#include "CshineT0MultiDigi.h"

#include "FairRootManager.h"
#include "FairLogger.h"

#include "TClonesArray.h"
#include "TRandom3.h"
#include "TMath.h"

#include <map>
#include <utility>
#include <vector>

CshineT0MultiDigitizer::CshineT0MultiDigitizer(const char* name)
  : FairTask(name), fPoints(nullptr), fDigis(nullptr),
    fT0RelRes(0.06), fMultiRelRes(0.10),
    fT0TimeSigmaNs(0.08), fMultiTimeSigmaNs(0.25),
    fT0ThrMeV(0.1), fMultiThrMeV(0.2) {}

CshineT0MultiDigitizer::~CshineT0MultiDigitizer() {}

InitStatus CshineT0MultiDigitizer::Init() {
  FairRootManager* ioman = FairRootManager::Instance();
  if (!ioman) return kFATAL;
  fPoints = static_cast<TClonesArray*>(ioman->GetObject("CshineT0MultiPoint"));
  if (!fPoints) {
    LOG(WARNING) << "CshineT0MultiDigitizer: No CshineT0MultiPoint branch found." << FairLogger::endl;
    return kSUCCESS; // non-fatal so older sim files without T0/Multi still digitize cleanly
  }
  fDigis = new TClonesArray("CshineT0MultiDigi");
  ioman->Register("CshineT0MultiDigi", "CshineT0Multi", fDigis, kTRUE);
  return kSUCCESS;
}

void CshineT0MultiDigitizer::Exec(Option_t*) {
  if (!fDigis) return;
  fDigis->Clear("C");
  if (!fPoints) return;

  struct Acc {
    Double_t eMeV   = 0.;
    Double_t tNs    = 1e9;
    Double_t tSigNs = 1e9;
    std::vector<Int_t> pointIds;
  };
  const Double_t kMinTimingEMeV = 0.01;
  std::map<std::pair<Int_t, Int_t>, Acc> accMap;

  Int_t nPts = fPoints->GetEntriesFast();
  for (Int_t i = 0; i < nPts; ++i) {
    CshineT0MultiPoint* pt = static_cast<CshineT0MultiPoint*>(fPoints->At(i));
    if (!pt) continue;
    Double_t eMeV = pt->GetEnergyLoss() * 1000.0;
    Double_t tNs  = pt->GetTime() * 1e9;
    if (eMeV <= 0.) continue;

    auto& a = accMap[std::make_pair(pt->GetSubType(), pt->GetUnitID())];
    a.eMeV += eMeV;
    if (tNs < a.tNs) a.tNs = tNs;
    if (eMeV >= kMinTimingEMeV && tNs < a.tSigNs) a.tSigNs = tNs;
    a.pointIds.push_back(i);
  }

  for (const auto& kv : accMap) {
    Int_t subType = kv.first.first;
    Int_t uid     = kv.first.second;
    const Acc& a  = kv.second;

    Double_t relRes = (subType == 0) ? fT0RelRes : fMultiRelRes;
    Double_t thr    = (subType == 0) ? fT0ThrMeV : fMultiThrMeV;
    Double_t tSig   = (subType == 0) ? fT0TimeSigmaNs : fMultiTimeSigmaNs;

    Double_t eSmeared = gRandom->Gaus(a.eMeV, a.eMeV * relRes);
    if (eSmeared < thr) continue;
    Double_t tRef     = (a.tSigNs < 1e8) ? a.tSigNs : a.tNs;
    Double_t tSmeared = gRandom->Gaus(tRef, tSig);

    Int_t adc = static_cast<Int_t>(eSmeared * 100.0);
    Int_t tdc = static_cast<Int_t>(tSmeared * 10.0);
    Int_t idx = fDigis->GetEntriesFast();
    CshineT0MultiDigi* digi = new ((*fDigis)[idx])
      CshineT0MultiDigi(subType, uid, eSmeared, tSmeared, adc, tdc);
    for (Int_t pid : a.pointIds) {
      digi->AddLink(FairLink(-1, FairRootManager::Instance()->GetEntryNr(), "CshineT0MultiPoint", pid));
    }
  }
}

ClassImp(CshineT0MultiDigitizer)
