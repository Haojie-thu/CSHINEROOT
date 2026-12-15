#include "CshineSsdDigitizer.h"
#include "CshineSsdPoint.h"
#include "CshineSsdDigi.h"

#include "FairRootManager.h"
#include "FairLogger.h"

#include "TClonesArray.h"
#include "TRandom3.h"
#include "TMath.h"

#include <map>
#include <tuple>
#include <vector>

namespace {
// Horn/Parlog CsI(Tl) light-response quenching: L(E,Z,A) = E - a2*A*Z^2 * ln(1 + E/(a2*A*Z^2))
Double_t QuenchCsILight(Double_t eMeV, Int_t pdg, Double_t a2MeV) {
  if (a2MeV <= 0. || eMeV <= 0.) return eMeV;
  Int_t Z = 0, A = 0;
  if (pdg == 2212) {
    Z = 1; A = 1;
  } else if (pdg > 1000000000) {
    Z = (pdg / 10000) % 1000;
    A = (pdg / 10) % 1000;
  } else {
    return eMeV; // electrons, gammas, pions: unquenched electron-equivalent scale
  }
  if (Z <= 0 || A <= 0) return eMeV;
  const Double_t c = a2MeV * static_cast<Double_t>(A * Z * Z);
  return eMeV - c * TMath::Log(1.0 + eMeV / c);
}
} // namespace

CshineSsdDigitizer::CshineSsdDigitizer(const char* name)
  : FairTask(name), fPoints(nullptr), fDigis(nullptr),
    fSiSigmaMeV(0.05), fCsIRelRes(0.02), fTimeSigmaNs(0.5),
    fSiThrMeV(0.2), fCsIThrMeV(0.5), fSiMaxMeV(0.0), fCsIMaxMeV(0.0),
    fCsIQuenchA2(0.75) {}

CshineSsdDigitizer::~CshineSsdDigitizer() {
  delete fDigis;
}

InitStatus CshineSsdDigitizer::Init() {
  FairRootManager* ioman = FairRootManager::Instance();
  if (!ioman) return kFATAL;
  fPoints = static_cast<TClonesArray*>(ioman->GetObject("CshineSsdPoint"));
  if (!fPoints) {
    LOG(WARNING) << "CshineSsdDigitizer: No CshineSsdPoint branch found." << FairLogger::endl;
    return kERROR;
  }
  fDigis = new TClonesArray("CshineSsdDigi");
  ioman->Register("CshineSsdDigi", "CshineSsd", fDigis, kTRUE);
  return kSUCCESS;
}

void CshineSsdDigitizer::Exec(Option_t*) {
  fDigis->Clear("C");
  if (!fPoints) return;

  struct Acc {
    Double_t eMeV    = 0.;
    Double_t tNs     = 1e9;
    Double_t tSigNs  = 1e9; // earliest time among points above timing-noise floor
    std::vector<Int_t> pointIds;
  };
  const Double_t kMinTimingEMeV = 0.01;
  // Key: (telescopeID, digiLayerID [1=L1, 2=L2F, 3=L2B, 4=CsI], channelID)
  std::map<std::tuple<Int_t, Int_t, Int_t>, Acc> accMap;

  auto addHit = [&](Int_t tel, Int_t dlay, Int_t ch, Double_t eMeV, Double_t tNs, Int_t pid) {
    auto& a = accMap[std::make_tuple(tel, dlay, ch)];
    a.eMeV += eMeV;
    if (tNs < a.tNs) a.tNs = tNs;
    if (eMeV >= kMinTimingEMeV && tNs < a.tSigNs) a.tSigNs = tNs;
    a.pointIds.push_back(pid);
  };

  Int_t nPts = fPoints->GetEntriesFast();
  for (Int_t i = 0; i < nPts; ++i) {
    CshineSsdPoint* pt = static_cast<CshineSsdPoint*>(fPoints->At(i));
    if (!pt) continue;
    Double_t eMeV = pt->GetEnergyLoss() * 1000.0;
    Double_t tNs  = pt->GetTime() * 1e9;
    if (eMeV <= 0.) continue;

    Int_t tel = pt->GetTelescopeID();
    Int_t lay = pt->GetLayerID();
    if (lay == 1) {
      addHit(tel, 1, pt->GetStripF(), eMeV, tNs, i);
    } else if (lay == 2) {
      // DSSD produces both front (layer 2) and back (layer 3) strip signals
      addHit(tel, 2, pt->GetStripF(), eMeV, tNs, i);
      addHit(tel, 3, pt->GetStripB(), eMeV, tNs, i);
    } else if (lay == 3) {
      Double_t lMeV = QuenchCsILight(eMeV, pt->GetPdgCode(), fCsIQuenchA2);
      addHit(tel, 4, pt->GetSubID(), lMeV, tNs, i);
    }
  }

  for (const auto& kv : accMap) {
    Int_t tel = std::get<0>(kv.first);
    Int_t lay = std::get<1>(kv.first);
    Int_t ch  = std::get<2>(kv.first);
    const Acc& a = kv.second;

    Double_t sigma = (lay == 4) ? (a.eMeV * fCsIRelRes) : fSiSigmaMeV;
    Double_t thr   = (lay == 4) ? fCsIThrMeV : fSiThrMeV;
    Double_t eMax  = (lay == 4) ? fCsIMaxMeV : fSiMaxMeV;
    Double_t eSmeared = gRandom->Gaus(a.eMeV, sigma);
    if (eSmeared < thr) continue;
    if (eMax > 0. && eSmeared > eMax) eSmeared = eMax;
    Double_t tRef = (a.tSigNs < 1e8) ? a.tSigNs : a.tNs;
    Double_t tSmeared = gRandom->Gaus(tRef, fTimeSigmaNs);

    Int_t adc = static_cast<Int_t>(eSmeared * ((lay == 4) ? 20.0 : 100.0));
    Int_t tdc = static_cast<Int_t>(tSmeared * 10.0);
    Int_t idx = fDigis->GetEntriesFast();
    CshineSsdDigi* digi = new ((*fDigis)[idx]) CshineSsdDigi(tel, lay, ch, eSmeared, tSmeared, adc, tdc);
    for (Int_t pid : a.pointIds) {
      digi->AddLink(FairLink(-1, FairRootManager::Instance()->GetEntryNr(), "CshineSsdPoint", pid));
    }
  }
}

ClassImp(CshineSsdDigitizer)
