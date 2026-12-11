#include "CshineRecoTask.h"
#include "CshineRecoEvent.h"
#include "CshineSsdDigi.h"
#include "CshineGammaDigi.h"
#include "CshineNeutronDigi.h"
#include "CshineT0MultiDigi.h"
#include "CshineAuxDigi.h"

#include "FairRootManager.h"
#include "FairMCEventHeader.h"
#include "FairLogger.h"

#include "TClonesArray.h"
#include "TMath.h"

#include <cmath>
#include <map>
#include <vector>

namespace {
constexpr Double_t kSpeedOfLightCmPerNs = 29.9792458;
constexpr Double_t kNeutronMassMeV      = 939.56542;
}

CshineRecoTask::CshineRecoTask(const char* name)
  : FairTask(name), fNeutronFlightPathCm(114.0), fCrosstalkDtNs(10.0),
    fMcHeader(nullptr), fSsdDigis(nullptr), fGammaDigis(nullptr),
    fNeutronDigis(nullptr), fT0MultiDigis(nullptr), fAuxDigis(nullptr),
    fRecoTracks(nullptr), fRecoNeutrons(nullptr), fRecoGammas(nullptr),
    fEventSummary(nullptr) {}

CshineRecoTask::~CshineRecoTask() {}

InitStatus CshineRecoTask::Init() {
  FairRootManager* ioman = FairRootManager::Instance();
  if (!ioman) return kFATAL;

  fMcHeader     = static_cast<FairMCEventHeader*>(ioman->GetObject("MCEventHeader."));
  fSsdDigis     = static_cast<TClonesArray*>(ioman->GetObject("CshineSsdDigi"));
  fGammaDigis   = static_cast<TClonesArray*>(ioman->GetObject("CshineGammaDigi"));
  fNeutronDigis = static_cast<TClonesArray*>(ioman->GetObject("CshineNeutronDigi"));
  fT0MultiDigis = static_cast<TClonesArray*>(ioman->GetObject("CshineT0MultiDigi"));
  fAuxDigis     = static_cast<TClonesArray*>(ioman->GetObject("CshineAuxDigi"));

  fRecoTracks   = new TClonesArray("CshineRecoTrack");
  fRecoNeutrons = new TClonesArray("CshineRecoNeutron");
  fRecoGammas   = new TClonesArray("CshineRecoGamma");
  fEventSummary = new TClonesArray("CshineEventSummary");

  ioman->Register("CshineRecoTrack",    "CshineReco", fRecoTracks,   kTRUE);
  ioman->Register("CshineRecoNeutron",  "CshineReco", fRecoNeutrons, kTRUE);
  ioman->Register("CshineRecoGamma",    "CshineReco", fRecoGammas,   kTRUE);
  ioman->Register("CshineEventSummary", "CshineReco", fEventSummary, kTRUE);

  LOG(INFO) << "CshineRecoTask initialized (L_n=" << fNeutronFlightPathCm
            << " cm, dt_xtalk=" << fCrosstalkDtNs << " ns)" << FairLogger::endl;
  return kSUCCESS;
}

void CshineRecoTask::Exec(Option_t*) {
  fRecoTracks->Clear();
  fRecoNeutrons->Clear();
  fRecoGammas->Clear();
  fEventSummary->Clear();

  // 1. Determine T0 reference time, Multiplicity count, and Gamma VETO flag
  Int_t multT0 = 0, multMulti = 0;
  Bool_t gammaVetoed = kFALSE;
  Double_t t0TimeNs = 0.;
  Double_t earliestT0 = 1e9;

  if (fT0MultiDigis) {
    for (Int_t i = 0; i < fT0MultiDigis->GetEntriesFast(); ++i) {
      auto* d = static_cast<CshineT0MultiDigi*>(fT0MultiDigis->At(i));
      if (!d) continue;
      if (d->GetSubType() == 0) {
        ++multT0;
        if (d->GetTimeNs() > -9000. && d->GetTimeNs() < earliestT0) earliestT0 = d->GetTimeNs();
      } else {
        ++multMulti;
      }
    }
  }
  if (fAuxDigis) {
    for (Int_t i = 0; i < fAuxDigis->GetEntriesFast(); ++i) {
      auto* d = static_cast<CshineAuxDigi*>(fAuxDigis->At(i));
      if (!d) continue;
      if (d->GetDetType() == 4) {
        ++multT0;
        if (d->GetTimeNs() > -9000. && d->GetTimeNs() < earliestT0) earliestT0 = d->GetTimeNs();
      } else if (d->GetDetType() == 6) {
        gammaVetoed = kTRUE;
      } else if (d->GetDetType() == 7) {
        ++multMulti;
      }
    }
  }
  if (earliestT0 < 1e8) t0TimeNs = earliestT0;

  // 2. SSDT telescope reconstruction (group leading L1, L2F, L2B, CsI per telescope)
  if (fSsdDigis) {
    struct TelAcc {
      Int_t sL1 = -1, sL2F = -1, sL2B = -1, csi = -1;
      Double_t eL1 = 0., eL2F = 0., eL2B = 0., eCsi = 0.;
      Double_t tNs = 1e9;
    };
    std::map<Int_t, TelAcc> telMap;
    for (Int_t i = 0; i < fSsdDigis->GetEntriesFast(); ++i) {
      auto* d = static_cast<CshineSsdDigi*>(fSsdDigis->At(i));
      if (!d) continue;
      auto& t = telMap[d->GetTelescopeID()];
      Double_t e = d->GetEnergyMeV();
      if (d->GetLayerID() == 1 && e > t.eL1)       { t.eL1  = e; t.sL1  = d->GetChannelID(); }
      else if (d->GetLayerID() == 2 && e > t.eL2F) { t.eL2F = e; t.sL2F = d->GetChannelID(); }
      else if (d->GetLayerID() == 3 && e > t.eL2B) { t.eL2B = e; t.sL2B = d->GetChannelID(); }
      else if (d->GetLayerID() == 4 && e > t.eCsi) { t.eCsi = e; t.csi  = d->GetChannelID(); }
      if (d->GetTimeNs() > -9000. && d->GetTimeNs() < t.tNs) t.tNs = d->GetTimeNs();
    }
    for (const auto& kv : telMap) {
      const TelAcc& t = kv.second;
      Double_t eL2 = (t.eL2F > 0. && t.eL2B > 0.) ? 0.5 * (t.eL2F + t.eL2B) : TMath::Max(t.eL2F, t.eL2B);
      Double_t tOut = (t.tNs < 1e8) ? (t.tNs - t0TimeNs) : -9999.;
      new ((*fRecoTracks)[fRecoTracks->GetEntriesFast()]) CshineRecoTrack(
        kv.first, t.sL1, t.sL2F, t.sL2B, t.csi, t.eL1, eL2, t.eCsi, tOut);
    }
  }

  // 3. Neutron TOF -> relativistic E_n + nearest-neighbor crosstalk flagging
  if (fNeutronDigis) {
    struct NHit { Int_t wall, unit; Double_t light, tof; };
    std::vector<NHit> nhits;
    for (Int_t i = 0; i < fNeutronDigis->GetEntriesFast(); ++i) {
      auto* d = static_cast<CshineNeutronDigi*>(fNeutronDigis->At(i));
      if (!d) continue;
      Double_t tof = (d->GetTimeNs() > -9000.) ? (d->GetTimeNs() - t0TimeNs) : -9999.;
      nhits.push_back({d->GetWallID(), d->GetUnitID(), d->GetLightMeVee(), tof});
    }
    for (size_t i = 0; i < nhits.size(); ++i) {
      Bool_t xtalk = kFALSE;
      for (size_t j = 0; j < nhits.size(); ++j) {
        if (i == j || nhits[i].wall != nhits[j].wall) continue;
        Int_t du = std::abs(nhits[i].unit - nhits[j].unit);
        if ((du == 1 || du == 4) && nhits[i].tof > -9000. && nhits[j].tof > -9000. &&
            std::fabs(nhits[i].tof - nhits[j].tof) < fCrosstalkDtNs &&
            nhits[j].tof < nhits[i].tof) {
          xtalk = kTRUE;
          break;
        }
      }
      Double_t beta = 0., eKinMeV = 0.;
      if (nhits[i].tof > 0.) {
        beta = fNeutronFlightPathCm / (kSpeedOfLightCmPerNs * nhits[i].tof);
        if (beta > 0. && beta < 0.999) {
          Double_t gamma = 1.0 / TMath::Sqrt(1.0 - beta * beta);
          eKinMeV = (gamma - 1.0) * kNeutronMassMeV;
        }
      }
      new ((*fRecoNeutrons)[fRecoNeutrons->GetEntriesFast()]) CshineRecoNeutron(
        nhits[i].wall, nhits[i].unit, nhits[i].light, nhits[i].tof, beta, eKinMeV, xtalk);
    }
  }

  // 4. Gamma EMC cluster sum (total energy + highest-energy seed crystal)
  if (fGammaDigis && fGammaDigis->GetEntriesFast() > 0) {
    Int_t seedID = -1, clSize = 0;
    Double_t eSeed = -1., eSum = 0., tSeed = -9999.;
    for (Int_t i = 0; i < fGammaDigis->GetEntriesFast(); ++i) {
      auto* d = static_cast<CshineGammaDigi*>(fGammaDigis->At(i));
      if (!d || d->GetEnergyMeV() <= 0.) continue;
      ++clSize;
      eSum += d->GetEnergyMeV();
      if (d->GetEnergyMeV() > eSeed) {
        eSeed  = d->GetEnergyMeV();
        seedID = d->GetCrystalID();
        tSeed  = (d->GetTimeNs() > -9000.) ? (d->GetTimeNs() - t0TimeNs) : -9999.;
      }
    }
    if (clSize > 0) {
      new ((*fRecoGammas)[fRecoGammas->GetEntriesFast()]) CshineRecoGamma(
        seedID, clSize, eSum, tSeed, gammaVetoed);
    }
  }

  // 5. Event summary (with true impact parameter b when available from MC)
  Double_t trueB = fMcHeader ? fMcHeader->GetB() : -1.0;
  new ((*fEventSummary)[0]) CshineEventSummary(
    fRecoTracks->GetEntriesFast(), fRecoNeutrons->GetEntriesFast(),
    fRecoGammas->GetEntriesFast(), multT0, multMulti, t0TimeNs, trueB);
}

ClassImp(CshineRecoTask)
