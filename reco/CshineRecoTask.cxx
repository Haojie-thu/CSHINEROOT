#include "CshineRecoTask.h"
#include "CshineRecoEvent.h"
#include "CshineSsdDigi.h"
#include "CshineGammaDigi.h"
#include "CshineNeutronDigi.h"
#include "CshineT0MultiDigi.h"
#include "CshineAuxDigi.h"

#include "FairRootManager.h"
#include "FairMCEventHeader.h"
#include "FairLink.h"
#include "FairLogger.h"

#include "TClonesArray.h"
#include "TMath.h"
#include "TVector3.h"

#include <algorithm>
#include <cmath>
#include <map>
#include <vector>

namespace {
constexpr Double_t kSpeedOfLightCmPerNs = 29.9792458;
constexpr Double_t kNeutronMassMeV      = 939.56542;
constexpr Double_t kDefaultT0RadiusCm   = 18.0; // NIMA 1070 Table 1 BaF2 T0 distance

// SSDT telescope centers matching geometry/create_cshine_geo.C (R = 42.0 cm, L2 z-offset = -3.8 cm)
void ComputeSsdLabAngles(Int_t telID, Int_t stripF, Int_t stripB, Bool_t useV2024Layout,
                         Double_t& thetaDeg, Double_t& phiDeg) {
  static const Double_t kTheta12[12] = {30., 46., 62., 30., 46., 62., 30., 46., 62., 30., 46., 62.};
  static const Double_t kPhi12[12]   = {62., 62., 62., 112., 112., 112., -62., -62., -62., -112., -112., -112.};
  static const Double_t kTheta24[8]  = {30., 46., 62., 30., 46., 62., 90., 70.};
  static const Double_t kPhi24[8]    = {62., 62., 62., 112., 112., 112., 90., -90.};

  const Int_t nTel = useV2024Layout ? 8 : 12;
  if (telID < 0 || telID >= nTel) {
    thetaDeg = -999.;
    phiDeg   = -999.;
    return;
  }
  const Double_t th = (useV2024Layout ? kTheta24[telID] : kTheta12[telID]) * TMath::DegToRad();
  const Double_t ph = (useV2024Layout ? kPhi24[telID]   : kPhi12[telID])   * TMath::DegToRad();
  const Double_t R  = 42.0;
  TVector3 center(-R * TMath::Sin(th) * TMath::Sin(ph),
                   R * TMath::Sin(th) * TMath::Cos(ph),
                   R * TMath::Cos(th));
  TVector3 w = center.Unit();
  TVector3 up(0., 1., 0.);
  TVector3 u = up.Cross(w);
  if (u.Mag() < 1e-6) u.SetXYZ(1., 0., 0.);
  else u = u.Unit();
  TVector3 v = w.Cross(u).Unit();

  // Local L2 DSSD strip offset (16 strips across 6.4 cm => 0.4 cm pitch)
  Double_t localX = (stripF >= 0 && stripF < 16) ? ((stripF - 7.5) * 0.4) : 0.0;
  Double_t localY = (stripB >= 0 && stripB < 16) ? ((stripB - 7.5) * 0.4) : 0.0;
  TVector3 hitPos = center + localX * u + localY * v - 3.8 * w;
  thetaDeg = hitPos.Theta() * TMath::RadToDeg();
  phiDeg   = hitPos.Phi()   * TMath::RadToDeg();
}
} // namespace

CshineRecoTask::CshineRecoTask(const char* name)
  : FairTask(name), fNeutronFlightPathCm(221.4), fCrosstalkDtNs(10.0),
    fT0FlightTimeNs(kDefaultT0RadiusCm / kSpeedOfLightCmPerNs),
    fRequireT0(kFALSE), fGammaFlashWindowNs(1.2), fNeutronBetaMax(0.75),
    fUseV2024SsdLayout(kFALSE),
    fMcHeader(nullptr), fSsdDigis(nullptr), fGammaDigis(nullptr),
    fNeutronDigis(nullptr), fT0MultiDigis(nullptr), fAuxDigis(nullptr),
    fRecoTracks(nullptr), fRecoNeutrons(nullptr), fRecoGammas(nullptr),
    fEventSummary(nullptr) {}

CshineRecoTask::~CshineRecoTask() {
  delete fRecoTracks;
  delete fRecoNeutrons;
  delete fRecoGammas;
  delete fEventSummary;
}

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
            << " cm, dt_xtalk=" << fCrosstalkDtNs
            << " ns, beta_max=" << fNeutronBetaMax << ")" << FairLogger::endl;
  return kSUCCESS;
}

void CshineRecoTask::Exec(Option_t*) {
  fRecoTracks->Clear("C");
  fRecoNeutrons->Clear("C");
  fRecoGammas->Clear("C");
  fEventSummary->Clear();

  const Int_t entryNr = FairRootManager::Instance()->GetEntryNr();

  // 1. Determine T0 reference time, Multiplicity count, and Gamma VETO flag
  Int_t multT0 = 0, multMulti = 0;
  Bool_t gammaVetoed = kFALSE;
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
  const Bool_t hasT0 = (earliestT0 < 1e8);
  const Double_t t0SummaryNs = hasT0 ? (earliestT0 - fT0FlightTimeNs) : -9999.;
  const Bool_t   hasTimeRef  = hasT0 || !fRequireT0;
  const Double_t t0RefNs     = hasT0 ? t0SummaryNs : 0.0;

  // 2. SSDT multi-hit reconstruction with L2F-L2B energy matching, CsI quadrant matching & angles
  if (fSsdDigis) {
    struct DigiRef { Int_t idx; Int_t ch; Double_t eMeV; Double_t tNs; };
    struct TelHits {
      std::vector<DigiRef> l1, l2f, l2b, csi;
    };
    std::map<Int_t, TelHits> telMap;
    for (Int_t i = 0; i < fSsdDigis->GetEntriesFast(); ++i) {
      auto* d = static_cast<CshineSsdDigi*>(fSsdDigis->At(i));
      if (!d || d->GetEnergyMeV() <= 0.) continue;
      DigiRef r{i, d->GetChannelID(), d->GetEnergyMeV(), d->GetTimeNs()};
      auto& th = telMap[d->GetTelescopeID()];
      if (d->GetLayerID() == 1)      th.l1.push_back(r);
      else if (d->GetLayerID() == 2) th.l2f.push_back(r);
      else if (d->GetLayerID() == 3) th.l2b.push_back(r);
      else if (d->GetLayerID() == 4) th.csi.push_back(r);
    }

    auto byEnergyDesc = [](const DigiRef& a, const DigiRef& b) { return a.eMeV > b.eMeV; };

    for (auto& kv : telMap) {
      Int_t telID = kv.first;
      auto& th = kv.second;
      std::sort(th.l1.begin(),  th.l1.end(),  byEnergyDesc);
      std::sort(th.l2f.begin(), th.l2f.end(), byEnergyDesc);
      std::sort(th.l2b.begin(), th.l2b.end(), byEnergyDesc);
      std::sort(th.csi.begin(), th.csi.end(), byEnergyDesc);

      std::vector<Bool_t> usedL1(th.l1.size(), kFALSE);
      std::vector<Bool_t> usedL2B(th.l2b.size(), kFALSE);
      std::vector<Bool_t> usedCsi(th.csi.size(), kFALSE);

      auto emitTrack = [&](Int_t sL1, Int_t sL2F, Int_t sL2B, Int_t csiId,
                           Double_t eL1, Double_t eL2, Double_t eCsi, Double_t tMin,
                           const std::vector<Int_t>& digiIds) {
        Double_t tOut = (hasTimeRef && tMin < 1e8) ? (tMin - t0RefNs) : -9999.;
        Double_t thetaDeg = -999., phiDeg = -999.;
        ComputeSsdLabAngles(telID, sL2F >= 0 ? sL2F : sL1, sL2B, fUseV2024SsdLayout, thetaDeg, phiDeg);
        auto* tr = new ((*fRecoTracks)[fRecoTracks->GetEntriesFast()]) CshineRecoTrack(
          telID, sL1, sL2F, sL2B, csiId, eL1, eL2, eCsi, tOut, thetaDeg, phiDeg);
        for (Int_t did : digiIds) {
          tr->AddLink(FairLink(-1, entryNr, "CshineSsdDigi", did));
        }
      };

      // Pair L2F with best energy-matched L2B, then geometrically aligned L1 and CsI
      for (size_t iF = 0; iF < th.l2f.size(); ++iF) {
        const auto& fHit = th.l2f[iF];
        Int_t bestB = -1;
        Double_t bestDiff = 1e9;
        for (size_t iB = 0; iB < th.l2b.size(); ++iB) {
          if (usedL2B[iB]) continue;
          Double_t diff = std::fabs(fHit.eMeV - th.l2b[iB].eMeV);
          Double_t tol  = TMath::Max(0.5, 0.15 * TMath::Max(fHit.eMeV, th.l2b[iB].eMeV));
          if (diff <= tol && diff < bestDiff) {
            bestDiff = diff;
            bestB = static_cast<Int_t>(iB);
          }
        }
        Int_t sL2B = -1;
        Double_t eL2 = fHit.eMeV;
        Double_t tMin = (fHit.tNs > -9000.) ? fHit.tNs : 1e9;
        std::vector<Int_t> links = {fHit.idx};
        if (bestB >= 0) {
          usedL2B[bestB] = kTRUE;
          sL2B = th.l2b[bestB].ch;
          eL2  = 0.5 * (fHit.eMeV + th.l2b[bestB].eMeV);
          if (th.l2b[bestB].tNs > -9000. && th.l2b[bestB].tNs < tMin) tMin = th.l2b[bestB].tNs;
          links.push_back(th.l2b[bestB].idx);
        }

        // Match closest L1 strip (same X-projection as L2F)
        Int_t sL1 = -1; Double_t eL1 = 0.;
        Int_t bestL1 = -1, bestDs = 999;
        for (size_t i1 = 0; i1 < th.l1.size(); ++i1) {
          if (usedL1[i1]) continue;
          Int_t ds = std::abs(th.l1[i1].ch - fHit.ch);
          if (ds <= 2 && ds < bestDs) { bestDs = ds; bestL1 = static_cast<Int_t>(i1); }
        }
        if (bestL1 >= 0) {
          usedL1[bestL1] = kTRUE;
          sL1 = th.l1[bestL1].ch;
          eL1 = th.l1[bestL1].eMeV;
          if (th.l1[bestL1].tNs > -9000. && th.l1[bestL1].tNs < tMin) tMin = th.l1[bestL1].tNs;
          links.push_back(th.l1[bestL1].idx);
        }

        // Match geometrically aligned CsI crystal (3x3 grid: col from stripF, row from stripB)
        Int_t csiId = -1; Double_t eCsi = 0.;
        Int_t expCol = TMath::Range(0, 2, (fHit.ch * 3) / 16);
        Int_t expRow = (sL2B >= 0) ? TMath::Range(0, 2, 2 - (sL2B * 3) / 16) : -1;
        Int_t bestC = -1, bestDist = 999;
        for (size_t iC = 0; iC < th.csi.size(); ++iC) {
          if (usedCsi[iC]) continue;
          Int_t cRow = th.csi[iC].ch / 3;
          Int_t cCol = th.csi[iC].ch % 3;
          Int_t dist = std::abs(cCol - expCol) + ((expRow >= 0) ? std::abs(cRow - expRow) : 0);
          if (dist <= 1 && dist < bestDist) { bestDist = dist; bestC = static_cast<Int_t>(iC); }
        }
        if (bestC >= 0) {
          usedCsi[bestC] = kTRUE;
          csiId = th.csi[bestC].ch;
          eCsi  = th.csi[bestC].eMeV;
          if (th.csi[bestC].tNs > -9000. && th.csi[bestC].tNs < tMin) tMin = th.csi[bestC].tNs;
          links.push_back(th.csi[bestC].idx);
        }

        emitTrack(sL1, fHit.ch, sL2B, csiId, eL1, eL2, eCsi, tMin, links);
      }

      // Fallback if only L1 or CsI fired with no L2F
      if (th.l2f.empty() && (!th.l1.empty() || !th.l2b.empty() || !th.csi.empty())) {
        Int_t sL1  = th.l1.empty()  ? -1 : th.l1[0].ch;
        Int_t sL2B = th.l2b.empty() ? -1 : th.l2b[0].ch;
        Int_t cId  = th.csi.empty() ? -1 : th.csi[0].ch;
        Double_t eL1  = th.l1.empty()  ? 0. : th.l1[0].eMeV;
        Double_t eL2B = th.l2b.empty() ? 0. : th.l2b[0].eMeV;
        Double_t eCsi = th.csi.empty() ? 0. : th.csi[0].eMeV;
        Double_t tMin = 1e9;
        std::vector<Int_t> links;
        if (!th.l1.empty())  { links.push_back(th.l1[0].idx);  if (th.l1[0].tNs  > -9000. && th.l1[0].tNs  < tMin) tMin = th.l1[0].tNs;  }
        if (!th.l2b.empty()) { links.push_back(th.l2b[0].idx); if (th.l2b[0].tNs > -9000. && th.l2b[0].tNs < tMin) tMin = th.l2b[0].tNs; }
        if (!th.csi.empty()) { links.push_back(th.csi[0].idx); if (th.csi[0].tNs > -9000. && th.csi[0].tNs < tMin) tMin = th.csi[0].tNs; }
        emitTrack(sL1, -1, sL2B, cId, eL1, eL2B, eCsi, tMin, links);
      }
    }
  }

  // 3. Neutron TOF -> relativistic E_n + 4-neighbor crosstalk + prompt gamma-flash discrimination
  if (fNeutronDigis) {
    struct NHit { Int_t digiIdx, wall, unit; Double_t light, tof; };
    std::vector<NHit> nhits;
    for (Int_t i = 0; i < fNeutronDigis->GetEntriesFast(); ++i) {
      auto* d = static_cast<CshineNeutronDigi*>(fNeutronDigis->At(i));
      if (!d) continue;
      Double_t tof = (hasTimeRef && d->GetTimeNs() > -9000.) ? (d->GetTimeNs() - t0RefNs) : -9999.;
      nhits.push_back({i, d->GetWallID(), d->GetUnitID(), d->GetLightMeVee(), tof});
    }
    for (size_t i = 0; i < nhits.size(); ++i) {
      const Int_t localI = nhits[i].unit % 20;
      const Int_t rowI   = localI % 4;
      const Int_t colI   = localI / 4;
      Bool_t xtalk = kFALSE;
      for (size_t j = 0; j < nhits.size(); ++j) {
        if (i == j || nhits[i].wall != nhits[j].wall) continue;
        const Int_t localJ = nhits[j].unit % 20;
        const Int_t rowJ   = localJ % 4;
        const Int_t colJ   = localJ / 4;
        const Bool_t isNeighbor = (colI == colJ && std::abs(rowI - rowJ) == 1) ||
                                  (rowI == rowJ && std::abs(colI - colJ) == 1);
        if (isNeighbor && nhits[i].tof > -9000. && nhits[j].tof > -9000. &&
            std::fabs(nhits[i].tof - nhits[j].tof) < fCrosstalkDtNs &&
            nhits[j].tof < nhits[i].tof) {
          xtalk = kTRUE;
          break;
        }
      }
      Double_t beta = 0., eKinMeV = 0.;
      Bool_t isGamma = kFALSE;
      if (nhits[i].tof > 0.) {
        // Neutron walls sit on a spherical frame of radius fNeutronFlightPathCm (~221.4 cm)
        const Double_t flightPathCm = fNeutronFlightPathCm;
        const Double_t tGammaNs = flightPathCm / kSpeedOfLightCmPerNs;
        beta = flightPathCm / (kSpeedOfLightCmPerNs * nhits[i].tof);
        if (nhits[i].tof <= (tGammaNs + fGammaFlashWindowNs) || beta >= fNeutronBetaMax) {
          isGamma = kTRUE;
        } else if (beta > 0.) {
          Double_t gamma = 1.0 / TMath::Sqrt(1.0 - beta * beta);
          eKinMeV = (gamma - 1.0) * kNeutronMassMeV;
        }
      }
      auto* rn = new ((*fRecoNeutrons)[fRecoNeutrons->GetEntriesFast()]) CshineRecoNeutron(
        nhits[i].wall, nhits[i].unit, nhits[i].light, nhits[i].tof, beta, eKinMeV, xtalk, isGamma);
      rn->AddLink(FairLink(-1, entryNr, "CshineNeutronDigi", nhits[i].digiIdx));
    }
  }

  // 4. Gamma EMC cluster sum (total energy + highest-energy seed crystal + FairLinks)
  //    MC anti-coincidence veto hits arrive as CshineGammaDigi with IsVeto() == kTRUE;
  //    2024 VME veto hits set gammaVetoed above via CshineAuxDigi (detType == 6).
  if (fGammaDigis && fGammaDigis->GetEntriesFast() > 0) {
    Int_t seedID = -1, clSize = 0;
    Double_t eSeed = -1., eSum = 0., tSeed = -9999.;
    std::vector<Int_t> gLinks;
    for (Int_t i = 0; i < fGammaDigis->GetEntriesFast(); ++i) {
      auto* d = static_cast<CshineGammaDigi*>(fGammaDigis->At(i));
      if (!d || d->GetEnergyMeV() <= 0.) continue;
      if (d->IsVeto()) {
        gammaVetoed = kTRUE;
        continue;
      }
      ++clSize;
      eSum += d->GetEnergyMeV();
      gLinks.push_back(i);
      if (d->GetEnergyMeV() > eSeed) {
        eSeed  = d->GetEnergyMeV();
        seedID = d->GetCrystalID();
        tSeed  = (hasTimeRef && d->GetTimeNs() > -9000.) ? (d->GetTimeNs() - t0RefNs) : -9999.;
      }
    }
    if (clSize > 0) {
      auto* rg = new ((*fRecoGammas)[fRecoGammas->GetEntriesFast()]) CshineRecoGamma(
        seedID, clSize, eSum, tSeed, gammaVetoed);
      for (Int_t gid : gLinks) {
        rg->AddLink(FairLink(-1, entryNr, "CshineGammaDigi", gid));
      }
    }
  }

  // 5. Event summary (with true impact parameter b when available from MC)
  Double_t trueB = fMcHeader ? fMcHeader->GetB() : -1.0;
  new ((*fEventSummary)[0]) CshineEventSummary(
    fRecoTracks->GetEntriesFast(), fRecoNeutrons->GetEntriesFast(),
    fRecoGammas->GetEntriesFast(), multT0, multMulti, t0SummaryNs, trueB);
}

ClassImp(CshineRecoTask)
