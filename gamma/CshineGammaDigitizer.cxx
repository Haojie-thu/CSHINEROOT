#include "CshineGammaDigitizer.h"
#include "CshineGammaPoint.h"
#include "CshineGammaDigi.h"

#include "FairRootManager.h"
#include "FairLogger.h"

#include "TClonesArray.h"
#include "TRandom3.h"
#include "TMath.h"

#include <map>
#include <utility>
#include <vector>

CshineGammaDigitizer::CshineGammaDigitizer(const char* name)
  : FairTask(name), fPoints(nullptr), fDigis(nullptr),
    fResStoch(0.05), fResConst(0.015), fTimeSigmaNs(0.3), fThrMeV(0.1),
    fVetoResStoch(0.08), fVetoResConst(0.02), fVetoTimeSigmaNs(0.4), fVetoThrMeV(0.1) {}

CshineGammaDigitizer::~CshineGammaDigitizer() {
  delete fDigis;
}

InitStatus CshineGammaDigitizer::Init() {
  FairRootManager* ioman = FairRootManager::Instance();
  if (!ioman) return kFATAL;
  fPoints = static_cast<TClonesArray*>(ioman->GetObject("CshineGammaPoint"));
  if (!fPoints) {
    LOG(WARNING) << "CshineGammaDigitizer: No CshineGammaPoint branch found." << FairLogger::endl;
    return kERROR;
  }
  fDigis = new TClonesArray("CshineGammaDigi");
  ioman->Register("CshineGammaDigi", "CshineGamma", fDigis, kTRUE);
  return kSUCCESS;
}

void CshineGammaDigitizer::Exec(Option_t*) {
  fDigis->Clear("C");
  if (!fPoints) return;

  struct Acc {
    Double_t eMeV   = 0.;
    Double_t tNs    = 1e9;
    Double_t tSigNs = 1e9; // earliest time among points above timing-noise floor
    std::vector<Int_t> pointIds;
  };
  const Double_t kMinTimingEMeV = 0.01;
  std::map<std::pair<Int_t, Int_t>, Acc> accMap; // (subType, crystalOrVetoID)

  Int_t nPts = fPoints->GetEntriesFast();
  for (Int_t i = 0; i < nPts; ++i) {
    CshineGammaPoint* pt = static_cast<CshineGammaPoint*>(fPoints->At(i));
    if (!pt) continue;
    Double_t eMeV = pt->GetEnergyLoss() * 1000.0;
    Double_t tNs  = pt->GetTime() * 1e9;
    if (eMeV <= 0.) continue;
    auto& a = accMap[std::make_pair(pt->GetSubType(), pt->GetCrystalID())];
    a.eMeV += eMeV;
    if (tNs < a.tNs) a.tNs = tNs;
    if (eMeV >= kMinTimingEMeV && tNs < a.tSigNs) a.tSigNs = tNs;
    a.pointIds.push_back(i);
  }

  for (const auto& kv : accMap) {
    Int_t subType = kv.first.first;
    Int_t cid     = kv.first.second;
    const Acc& a  = kv.second;

    const Double_t stoch = (subType == 1) ? fVetoResStoch    : fResStoch;
    const Double_t cnst  = (subType == 1) ? fVetoResConst    : fResConst;
    const Double_t thr   = (subType == 1) ? fVetoThrMeV      : fThrMeV;
    const Double_t tSig  = (subType == 1) ? fVetoTimeSigmaNs : fTimeSigmaNs;

    Double_t relRes = TMath::Sqrt((stoch * stoch) / a.eMeV + cnst * cnst);
    Double_t eSmeared = gRandom->Gaus(a.eMeV, a.eMeV * relRes);
    if (eSmeared < thr) continue;
    Double_t tRef = (a.tSigNs < 1e8) ? a.tSigNs : a.tNs;
    Double_t tSmeared = gRandom->Gaus(tRef, tSig);

    Int_t adc = static_cast<Int_t>(eSmeared * 40.0);
    Int_t tdc = static_cast<Int_t>(tSmeared * 10.0);
    Int_t idx = fDigis->GetEntriesFast();
    CshineGammaDigi* digi = new ((*fDigis)[idx]) CshineGammaDigi(cid, eSmeared, tSmeared, adc, tdc, subType);
    for (Int_t pid : a.pointIds) {
      digi->AddLink(FairLink(-1, FairRootManager::Instance()->GetEntryNr(), "CshineGammaPoint", pid));
    }
  }
}

ClassImp(CshineGammaDigitizer)
