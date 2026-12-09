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

CshineSsdDigitizer::CshineSsdDigitizer(const char* name)
  : FairTask(name), fPoints(nullptr), fDigis(nullptr),
    fSiSigmaMeV(0.05), fCsIRelRes(0.02), fTimeSigmaNs(0.5),
    fSiThrMeV(0.2), fCsIThrMeV(0.5) {}

CshineSsdDigitizer::~CshineSsdDigitizer() {}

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
  fDigis->Clear();
  if (!fPoints) return;

  struct Acc {
    Double_t eMeV = 0.;
    Double_t tNs  = 1e9;
    std::vector<Int_t> pointIds;
  };
  // Key: (telescopeID, digiLayerID [1=L1, 2=L2F, 3=L2B, 4=CsI], channelID)
  std::map<std::tuple<Int_t, Int_t, Int_t>, Acc> accMap;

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
      auto& a = accMap[std::make_tuple(tel, 1, pt->GetStripF())];
      a.eMeV += eMeV;
      if (tNs < a.tNs) a.tNs = tNs;
      a.pointIds.push_back(i);
    } else if (lay == 2) {
      // DSSD produces both front (layer 2) and back (layer 3) strip signals
      auto& af = accMap[std::make_tuple(tel, 2, pt->GetStripF())];
      af.eMeV += eMeV;
      if (tNs < af.tNs) af.tNs = tNs;
      af.pointIds.push_back(i);

      auto& ab = accMap[std::make_tuple(tel, 3, pt->GetStripB())];
      ab.eMeV += eMeV;
      if (tNs < ab.tNs) ab.tNs = tNs;
      ab.pointIds.push_back(i);
    } else if (lay == 3) {
      auto& ac = accMap[std::make_tuple(tel, 4, pt->GetSubID())];
      ac.eMeV += eMeV;
      if (tNs < ac.tNs) ac.tNs = tNs;
      ac.pointIds.push_back(i);
    }
  }

  for (const auto& kv : accMap) {
    Int_t tel = std::get<0>(kv.first);
    Int_t lay = std::get<1>(kv.first);
    Int_t ch  = std::get<2>(kv.first);
    const Acc& a = kv.second;

    Double_t sigma = (lay == 4) ? (a.eMeV * fCsIRelRes) : fSiSigmaMeV;
    Double_t thr   = (lay == 4) ? fCsIThrMeV : fSiThrMeV;
    Double_t eSmeared = gRandom->Gaus(a.eMeV, sigma);
    if (eSmeared < thr) continue;
    Double_t tSmeared = gRandom->Gaus(a.tNs, fTimeSigmaNs);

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
