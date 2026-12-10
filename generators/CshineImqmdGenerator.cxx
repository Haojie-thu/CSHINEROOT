#include "CshineImqmdGenerator.h"
#include "FairPrimaryGenerator.h"
#include "FairMCEventHeader.h"
#include "FairRunSim.h"
#include "FairIon.h"
#include "FairLogger.h"

#include "TDatabasePDG.h"
#include "TParticlePDG.h"
#include "TRandom.h"
#include "TMath.h"

#include <set>
#include <sstream>
#include <string>
#include <utility>
#include <iostream>

namespace {
constexpr Double_t kAmuGeV = 0.93149410242;
}

CshineImqmdGenerator::CshineImqmdGenerator()
  : FairGenerator("CshineImqmdGenerator", "ImQMD+GEMINI Event Generator"),
    fFileName(""), fOnlyNucleons(kFALSE), fRandomPhi(kFALSE), fIonsRegistered(kFALSE),
    fVx(0.), fVy(0.), fVz(0.), fSigmaX(0.), fSigmaY(0.), fSigmaZ(0.), fBetaCM(0.) {}

CshineImqmdGenerator::CshineImqmdGenerator(const char* fileName)
  : FairGenerator("CshineImqmdGenerator", "ImQMD+GEMINI Event Generator"),
    fFileName(fileName), fOnlyNucleons(kFALSE), fRandomPhi(kFALSE), fIonsRegistered(kFALSE),
    fVx(0.), fVy(0.), fVz(0.), fSigmaX(0.), fSigmaY(0.), fSigmaZ(0.), fBetaCM(0.) {
  RegisterIons();
}

CshineImqmdGenerator::~CshineImqmdGenerator() {
  if (fInputFile.is_open()) fInputFile.close();
}

void CshineImqmdGenerator::SetInputFile(const char* fileName) {
  fFileName = fileName;
  fIonsRegistered = kFALSE;
  RegisterIons();
}

void CshineImqmdGenerator::SetBeamEnergyMeVPerU(Double_t eBeamMeVu, Double_t projA, Double_t targA) {
  if (eBeamMeVu <= 0. || projA <= 0. || targA <= 0.) {
    fBetaCM = 0.;
    return;
  }
  const Double_t mProj = projA * kAmuGeV;
  const Double_t mTarg = targA * kAmuGeV;
  const Double_t eProj = mProj + projA * (eBeamMeVu * 1e-3);
  const Double_t pProj = TMath::Sqrt(TMath::Max(0., eProj * eProj - mProj * mProj));
  fBetaCM = pProj / (eProj + mTarg);
  LOG(INFO) << "CshineImqmdGenerator: configured CM->Lab boost beta_z = " << fBetaCM
            << " (E_beam=" << eBeamMeVu << " MeV/u, A_p=" << projA << ", A_t=" << targA << ")"
            << FairLogger::endl;
}

Int_t CshineImqmdGenerator::RegisterIons() {
  if (fIonsRegistered || fFileName.IsNull()) return 0;
  FairRunSim* run = FairRunSim::Instance();
  if (!run) return 0;

  std::ifstream scan(fFileName.Data());
  if (!scan.is_open()) return 0;

  std::set<std::pair<Int_t, Int_t>> ionSet;
  std::string line;
  while (std::getline(scan, line)) {
    if (line.empty() || line[0] == '#') continue;
    std::istringstream hdr(line);
    Int_t nTracks = 0, evtId = 0;
    Double_t b = 0.;
    if (!(hdr >> nTracks >> b >> evtId) || nTracks <= 0) continue;
    for (Int_t i = 0; i < nTracks; ++i) {
      if (!std::getline(scan, line)) break;
      std::istringstream pss(line);
      Int_t Z = 0, N = 0;
      Double_t px = 0., py = 0., pz = 0.;
      if (!(pss >> Z >> N >> px >> py >> pz)) continue;
      Int_t A = Z + N;
      if (Z >= 1 && A >= 2) {
        ionSet.insert(std::make_pair(Z, A));
      }
    }
  }

  TDatabasePDG* pdgDB = TDatabasePDG::Instance();
  Int_t nReg = 0;
  for (const auto& za : ionSet) {
    Int_t Z = za.first;
    Int_t A = za.second;
    Int_t pdg = 1000000000 + Z * 10000 + A * 10;
    if (pdgDB && pdgDB->GetParticle(pdg)) continue; // already known (e.g. d, t, He3, alpha)
    TString ionName = Form("CshineIon_Z%d_A%d", Z, A);
    run->AddNewIon(new FairIon(ionName.Data(), Z, A, Z));
    ++nReg;
  }
  fIonsRegistered = kTRUE;
  if (nReg > 0) {
    LOG(INFO) << "CshineImqmdGenerator: registered " << nReg
              << " unique ion species from " << fFileName.Data() << FairLogger::endl;
  }
  return nReg;
}

Bool_t CshineImqmdGenerator::Init() {
  if (fInputFile.is_open()) fInputFile.close();
  fInputFile.open(fFileName.Data());
  if (!fInputFile.is_open()) {
    LOG(FATAL) << "CshineImqmdGenerator: cannot open " << fFileName.Data() << FairLogger::endl;
    return kFALSE;
  }
  LOG(INFO) << "CshineImqmdGenerator opened " << fFileName.Data()
            << " (betaCM=" << fBetaCM << ", onlyNucleons=" << fOnlyNucleons
            << ", randomPhi=" << fRandomPhi << ")" << FairLogger::endl;
  return kTRUE;
}

Bool_t CshineImqmdGenerator::ReadEvent(FairPrimaryGenerator* primGen) {
  if (!fInputFile.is_open()) {
    if (!Init()) return kFALSE;
  }

  std::string line;
  Int_t nTracks = 0;
  Double_t b = 0.;
  Int_t evtId = 0;
  Bool_t gotHeader = kFALSE;

  // Read event header line
  while (std::getline(fInputFile, line)) {
    if (line.empty() || line[0] == '#') continue;
    std::istringstream iss(line);
    if (iss >> nTracks >> b >> evtId) {
      gotHeader = kTRUE;
      break;
    }
  }
  if (!gotHeader || nTracks <= 0) {
    LOG(INFO) << "CshineImqmdGenerator: reached end of input file." << FairLogger::endl;
    return kFALSE;
  }

  // Propagate true impact parameter and event ID into FairMCEventHeader
  FairMCEventHeader* evtHeader = primGen->GetEvent();
  if (evtHeader) {
    evtHeader->SetB(b);
    evtHeader->SetEventID(static_cast<UInt_t>(evtId));
  }

  // Event-level vertex (with optional Gaussian beam-spot/target smearing) and RP rotation
  Double_t vx = fVx + (fSigmaX > 0. ? gRandom->Gaus(0., fSigmaX) : 0.);
  Double_t vy = fVy + (fSigmaY > 0. ? gRandom->Gaus(0., fSigmaY) : 0.);
  Double_t vz = fVz + (fSigmaZ > 0. ? gRandom->Gaus(0., fSigmaZ) : 0.);

  Double_t phiRP = fRandomPhi ? gRandom->Uniform(0., TMath::TwoPi()) : 0.;
  Double_t cosPhi = TMath::Cos(phiRP);
  Double_t sinPhi = TMath::Sin(phiRP);

  const Bool_t doBoost = (TMath::Abs(fBetaCM) > 1e-12 && TMath::Abs(fBetaCM) < 1.0);
  const Double_t gammaCM = doBoost ? (1.0 / TMath::Sqrt(1.0 - fBetaCM * fBetaCM)) : 1.0;
  TDatabasePDG* pdgDB = TDatabasePDG::Instance();

  Int_t added = 0;
  for (Int_t i = 0; i < nTracks; ++i) {
    if (!std::getline(fInputFile, line)) break;
    std::istringstream iss(line);
    Int_t Z = 0, N = 0;
    Double_t pxMeV = 0., pyMeV = 0., pzMeV = 0.;
    if (!(iss >> Z >> N >> pxMeV >> pyMeV >> pzMeV)) continue;

    Int_t A = Z + N;
    Int_t pdg = 0;
    Double_t massGeV = 0.;

    if (Z == 0 && N == 0) {
      // Bremsstrahlung / prompt gamma ray
      if (pxMeV == 0. && pyMeV == 0. && pzMeV == 0.) continue;
      pdg = 22;
      massGeV = 0.;
    } else if (Z == 0 && N == 1) {
      pdg = 2112; // neutron
      TParticlePDG* p = pdgDB->GetParticle(pdg);
      massGeV = p ? p->Mass() : 0.93956542;
    } else if (Z == 1 && N == 0) {
      pdg = 2212; // proton
      TParticlePDG* p = pdgDB->GetParticle(pdg);
      massGeV = p ? p->Mass() : 0.93827208;
    } else {
      if (fOnlyNucleons) continue;
      if (Z <= 0 || A < 2) continue; // skip unphysical neutral multi-neutron clusters
      // Standard PDG ion code: 10LZZZAAAI (L=0, I=0)
      pdg = 1000000000 + Z * 10000 + A * 10;
      TParticlePDG* p = pdgDB->GetParticle(pdg);
      massGeV = p ? p->Mass() : (A * kAmuGeV);
    }

    Double_t px = pxMeV * 1e-3;
    Double_t py = pyMeV * 1e-3;
    Double_t pz = pzMeV * 1e-3;

    if (fRandomPhi) {
      Double_t rx = px * cosPhi - py * sinPhi;
      Double_t ry = px * sinPhi + py * cosPhi;
      px = rx;
      py = ry;
    }

    if (doBoost) {
      Double_t eCM = TMath::Sqrt(px * px + py * py + pz * pz + massGeV * massGeV);
      pz = gammaCM * (pz + fBetaCM * eCM);
    }

    primGen->AddTrack(pdg, px, py, pz, vx, vy, vz);
    ++added;
  }

  LOG(INFO) << "CshineImqmdGenerator: Event " << evtId << " (b=" << b
            << " fm, betaCM=" << fBetaCM << ") injected " << added << " / " << nTracks
            << " tracks." << FairLogger::endl;
  return kTRUE;
}

ClassImp(CshineImqmdGenerator)
