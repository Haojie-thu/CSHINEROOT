#include "CshineNeutronDigitizer.h"
#include "CshineNeutronPoint.h"
#include "CshineNeutronDigi.h"

#include "FairRootManager.h"
#include "FairLogger.h"

#include "TClonesArray.h"
#include "TRandom3.h"
#include "TMath.h"

#include <algorithm>
#include <map>
#include <vector>

namespace {
constexpr Double_t kSpeedOfLightCmPerNs = 29.9792458;
}

CshineNeutronDigitizer::CshineNeutronDigitizer(const char* name)
  : FairTask(name), fPoints(nullptr), fDigis(nullptr),
    fLightScale(1.0), fLightResStoch(0.08), fLightResConst(0.02),
    fTimeSigmaNs(0.4), fThrMeVee(0.1), fMaxLightMeVee(0.0),
    fTdcMinNs(0.0), fTdcMaxNs(0.0), fPileupGateNs(15.0),
    fBarBackRadiusCm(228.9), fBarDepthCm(15.0), fRefractiveIndex(1.58) {}

CshineNeutronDigitizer::~CshineNeutronDigitizer() {
  delete fDigis;
}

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

  struct PtEntry {
    Int_t    pointId;
    Int_t    wallID;
    Double_t edepMeV;
    Double_t lightMeVee;
    Double_t tPmtNs; // hit time + optical light propagation to rear PMT
  };
  const Double_t kMinTimingLightMeVee = 0.01;
  const Double_t vLightCmPerNs = (fRefractiveIndex > 0.) ? (kSpeedOfLightCmPerNs / fRefractiveIndex) : kSpeedOfLightCmPerNs;
  std::map<Int_t, std::vector<PtEntry>> unitPts;

  Int_t nPts = fPoints->GetEntriesFast();
  for (Int_t i = 0; i < nPts; ++i) {
    CshineNeutronPoint* pt = static_cast<CshineNeutronPoint*>(fPoints->At(i));
    if (!pt) continue;
    Double_t eMeV = pt->GetEnergyLoss() * 1000.0;
    Double_t lMeVee = pt->GetLightYield() * fLightScale;
    Double_t tNs = pt->GetTime() * 1e9;
    if (eMeV <= 0. && lMeVee <= 0.) continue;

    Double_t rHitCm = TMath::Sqrt(pt->GetX() * pt->GetX() + pt->GetY() * pt->GetY() + pt->GetZ() * pt->GetZ());
    Double_t distToPmtCm = TMath::Range(0.0, fBarDepthCm, fBarBackRadiusCm - rHitCm);
    Double_t tPmtNs = tNs + distToPmtCm / vLightCmPerNs;
    unitPts[pt->GetUnitID()].push_back({i, pt->GetWallID(), eMeV, lMeVee, tPmtNs});
  }

  for (auto& kv : unitPts) {
    Int_t uid = kv.first;
    auto& pts = kv.second;
    std::sort(pts.begin(), pts.end(),
              [](const PtEntry& a, const PtEntry& b) { return a.tPmtNs < b.tPmtNs; });

    // Cluster points into separate pulses whenever separated by > fPileupGateNs
    size_t start = 0;
    while (start < pts.size()) {
      Int_t wallID = pts[start].wallID;
      Double_t tGateStart = pts[start].tPmtNs;
      Double_t edepMeV = 0.;
      Double_t lightMeVee = 0.;
      Double_t tNs = 1e9;
      Double_t tSigNs = 1e9;
      std::vector<Int_t> pointIds;

      size_t k = start;
      while (k < pts.size() && (fPileupGateNs <= 0. || (pts[k].tPmtNs - tGateStart) <= fPileupGateNs)) {
        edepMeV    += pts[k].edepMeV;
        lightMeVee += pts[k].lightMeVee;
        if (pts[k].tPmtNs < tNs) tNs = pts[k].tPmtNs;
        if (pts[k].lightMeVee >= kMinTimingLightMeVee && pts[k].tPmtNs < tSigNs) {
          tSigNs = pts[k].tPmtNs;
        }
        pointIds.push_back(pts[k].pointId);
        ++k;
      }
      start = k;

      if (lightMeVee <= 0.) continue;
      Double_t relRes = TMath::Sqrt((fLightResStoch * fLightResStoch) / lightMeVee
                                    + fLightResConst * fLightResConst);
      Double_t lSmeared = gRandom->Gaus(lightMeVee, lightMeVee * relRes);
      if (lSmeared < fThrMeVee) continue;
      if (fMaxLightMeVee > 0. && lSmeared > fMaxLightMeVee) lSmeared = fMaxLightMeVee;
      Double_t tRef = (tSigNs < 1e8) ? tSigNs : tNs;
      Double_t tSmeared = gRandom->Gaus(tRef, fTimeSigmaNs);
      if (fTdcMaxNs > fTdcMinNs && (tSmeared < fTdcMinNs || tSmeared > fTdcMaxNs)) continue;

      Int_t adc = static_cast<Int_t>(lSmeared * 200.0);
      Int_t tdc = static_cast<Int_t>(tSmeared * 10.0);
      Int_t idx = fDigis->GetEntriesFast();
      CshineNeutronDigi* digi = new ((*fDigis)[idx])
        CshineNeutronDigi(wallID, uid, edepMeV, lSmeared, tSmeared, adc, tdc);
      for (Int_t pid : pointIds) {
        digi->AddLink(FairLink(-1, FairRootManager::Instance()->GetEntryNr(), "CshineNeutronPoint", pid));
      }
    }
  }
}

ClassImp(CshineNeutronDigitizer)
