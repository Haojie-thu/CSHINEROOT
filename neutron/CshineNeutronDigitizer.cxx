#include "CshineNeutronDigitizer.h"
#include "CshineNeutronPoint.h"
#include "CshineNeutronDigi.h"

#include "FairRootManager.h"
#include "FairLogger.h"

#include "TClonesArray.h"
#include "TRandom3.h"
#include "TMath.h"

#include <map>
#include <vector>

CshineNeutronDigitizer::CshineNeutronDigitizer(const char* name)
  : FairTask(name), fPoints(nullptr), fDigis(nullptr),
    fLightScale(1.0), fLightResStoch(0.08), fLightResConst(0.02),
    fTimeSigmaNs(0.4), fThrMeVee(0.1) {}

CshineNeutronDigitizer::~CshineNeutronDigitizer() {}

InitStatus CshineNeutronDigitizer::Init() {
  FairRootManager* ioman = FairRootManager::Instance();
  if (!ioman) return kFATAL;
  fPoints = static_cast<TClonesArray*>(ioman->GetObject("CshineNeutronPoint"));
  if (!fPoints) {
    LOG(WARNING) << "CshineNeutronDigitizer: No CshineNeutronPoint branch found." << FairLogger::endl;
    return kERROR;
  }
  fDigis = new TClonesArray("CshineNeutronDigi");
  ioman->Register("CshineNeutronDigi", "CshineNeutron", fDigis, kTRUE);
  return kSUCCESS;
}

void CshineNeutronDigitizer::Exec(Option_t*) {
  fDigis->Clear("C");
  if (!fPoints) return;

  struct Acc {
    Int_t    wallID = -1;
    Double_t edepMeV = 0.;
    Double_t lightMeVee = 0.;
    Double_t tNs = 1e9;
    Double_t tSigNs = 1e9; // earliest time among points above timing-noise floor
    std::vector<Int_t> pointIds;
  };
  const Double_t kMinTimingLightMeVee = 0.01;
  std::map<Int_t, Acc> accMap;

  Int_t nPts = fPoints->GetEntriesFast();
  for (Int_t i = 0; i < nPts; ++i) {
    CshineNeutronPoint* pt = static_cast<CshineNeutronPoint*>(fPoints->At(i));
    if (!pt) continue;
    Double_t eMeV = pt->GetEnergyLoss() * 1000.0;
    Double_t lMeVee = pt->GetLightYield() * fLightScale;
    Double_t tNs = pt->GetTime() * 1e9;
    if (eMeV <= 0. && lMeVee <= 0.) continue;

    auto& a = accMap[pt->GetUnitID()];
    a.wallID = pt->GetWallID();
    a.edepMeV += eMeV;
    a.lightMeVee += lMeVee;
    if (tNs < a.tNs) a.tNs = tNs;
    if (lMeVee >= kMinTimingLightMeVee && tNs < a.tSigNs) a.tSigNs = tNs;
    a.pointIds.push_back(i);
  }

  for (const auto& kv : accMap) {
    Int_t uid = kv.first;
    const Acc& a = kv.second;
    if (a.lightMeVee <= 0.) continue;

    Double_t relRes = TMath::Sqrt((fLightResStoch * fLightResStoch) / a.lightMeVee
                                  + fLightResConst * fLightResConst);
    Double_t lSmeared = gRandom->Gaus(a.lightMeVee, a.lightMeVee * relRes);
    if (lSmeared < fThrMeVee) continue;
    Double_t tRef = (a.tSigNs < 1e8) ? a.tSigNs : a.tNs;
    Double_t tSmeared = gRandom->Gaus(tRef, fTimeSigmaNs);

    Int_t adc = static_cast<Int_t>(lSmeared * 200.0);
    Int_t tdc = static_cast<Int_t>(tSmeared * 10.0);
    Int_t idx = fDigis->GetEntriesFast();
    CshineNeutronDigi* digi = new ((*fDigis)[idx])
      CshineNeutronDigi(a.wallID, uid, a.edepMeV, lSmeared, tSmeared, adc, tdc);
    for (Int_t pid : a.pointIds) {
      digi->AddLink(FairLink(-1, FairRootManager::Instance()->GetEntryNr(), "CshineNeutronPoint", pid));
    }
  }
}

ClassImp(CshineNeutronDigitizer)
