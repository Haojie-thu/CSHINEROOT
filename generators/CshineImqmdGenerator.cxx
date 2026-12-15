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
#include <vector>
#include <iostream>

namespace {
constexpr Double_t kAmuGeV = 0.93149410242;

void TokenizeLine(const std::string& line, std::vector<std::string>& tokens) {
  tokens.clear();
  std::istringstream iss(line);
  std::string tok;
  while (iss >> tok) tokens.push_back(tok);
}
} // namespace

CshineImqmdGenerator::CshineImqmdGenerator()
  : FairGenerator("CshineImqmdGenerator", "ImQMD+GEMINI Event Generator"),
    fFileName(""), fInputFormat(kParticipantLab),
    fHasPendingLine(kFALSE), fOnlyNucleons(kFALSE), fRandomPhi(kFALSE),
    fIonsRegistered(kFALSE),
    fVx(0.), fVy(0.), fVz(0.), fSigmaX(0.), fSigmaY(0.), fSigmaZ(0.), fBetaCM(0.) {}

CshineImqmdGenerator::CshineImqmdGenerator(const char* fileName, EInputFormat fmt)
  : FairGenerator("CshineImqmdGenerator", "ImQMD+GEMINI Event Generator"),
    fFileName(fileName), fInputFormat(fmt),
    fHasPendingLine(kFALSE), fOnlyNucleons(kFALSE), fRandomPhi(kFALSE),
    fIonsRegistered(kFALSE),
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

void CshineImqmdGenerator::SetInputFormat(EInputFormat fmt) {
  if (fInputFormat != fmt) {
    fInputFormat = fmt;
    fIonsRegistered = kFALSE;
    if (!fFileName.IsNull()) RegisterIons();
  }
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

void CshineImqmdGenerator::LoadBMapSidecar() {
  fBMap.clear();
  if (fFileName.IsNull()) return;
  std::string bmapPath = std::string(fFileName.Data()) + ".bmap";
  std::ifstream bfin(bmapPath.c_str());
  if (!bfin.is_open()) return;
  Int_t evtId = 0;
  Double_t b = 0.;
  while (bfin >> evtId >> b) {
    fBMap[evtId] = b;
  }
}

Int_t CshineImqmdGenerator::RegisterIons() {
  if (fIonsRegistered || fFileName.IsNull()) return 0;
  FairRunSim* run = FairRunSim::Instance();
  if (!run) return 0;

  std::ifstream scan(fFileName.Data());
  if (!scan.is_open()) return 0;

  std::set<std::pair<Int_t, Int_t>> ionSet;
  std::string line;
  std::vector<std::string> cols;

  if (fInputFormat == kParticipantLab) {
    while (std::getline(scan, line)) {
      if (line.empty() || line[0] == '#') continue;
      TokenizeLine(line, cols);
      if (cols.size() < 8 || cols.size() == 14) continue;
      Int_t tag = std::atoi(cols[6].c_str());
      Int_t coNum = std::atoi(cols[7].c_str());
      if (tag >= 100) {
        Int_t Z = tag - 100;
        Int_t A = coNum;
        if (Z >= 1 && A >= 2) {
          ionSet.insert(std::make_pair(Z, A));
        }
      }
    }
  } else {
    while (std::getline(scan, line)) {
      if (line.empty() || line[0] == '#') continue;
      std::istringstream hdr(line);
      Int_t nTracks = 0, evtId = 0;
      Double_t b = 0.;
      if (!(hdr >> nTracks >> b >> evtId) || nTracks < 0) continue;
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
  if (!fIonsRegistered) RegisterIons();

  if (fInputFile.is_open()) fInputFile.close();
  fPendingLine.clear();
  fHasPendingLine = kFALSE;

  fInputFile.open(fFileName.Data());
  if (!fInputFile.is_open()) {
    LOG(FATAL) << "CshineImqmdGenerator: cannot open " << fFileName.Data() << FairLogger::endl;
    return kFALSE;
  }

  if (fInputFormat == kParticipantLab) {
    LoadBMapSidecar();
    LOG(INFO) << "CshineImqmdGenerator opened " << fFileName.Data()
              << " [format=kParticipantLab, units=GeV/c total momentum, frame=Lab (no boost)"
              << ", bmapEntries=" << fBMap.size()
              << ", onlyNucleons=" << fOnlyNucleons
              << ", randomPhi=" << fRandomPhi << "]" << FairLogger::endl;
  } else {
    LOG(INFO) << "CshineImqmdGenerator opened " << fFileName.Data()
              << " [format=kGeminiOutCM, units=MeV/c per nucleon (p/A * A), frame=CM"
              << ", betaCM=" << fBetaCM
              << ", onlyNucleons=" << fOnlyNucleons
              << ", randomPhi=" << fRandomPhi << "]" << FairLogger::endl;
  }
  return kTRUE;
}

Bool_t CshineImqmdGenerator::ReadEvent(FairPrimaryGenerator* primGen) {
  if (!fInputFile.is_open()) {
    if (!Init()) return kFALSE;
  }
  if (fInputFormat == kParticipantLab) {
    return ReadEventParticipantLab(primGen);
  }
  return ReadEventGeminiOutCM(primGen);
}

Bool_t CshineImqmdGenerator::ReadEventParticipantLab(FairPrimaryGenerator* primGen) {
  std::string line;
  std::vector<std::string> cols;
  Int_t evtId = 0;
  Bool_t gotHeader = kFALSE;

  // 1. Locate next 14-column event header (using pending line from previous event if present)
  while (true) {
    if (fHasPendingLine) {
      line = fPendingLine;
      fPendingLine.clear();
      fHasPendingLine = kFALSE;
    } else if (!std::getline(fInputFile, line)) {
      break;
    }
    if (line.empty() || line[0] == '#') continue;
    TokenizeLine(line, cols);
    if (cols.size() == 14) {
      evtId = std::atoi(cols[0].c_str());
      gotHeader = kTRUE;
      break;
    }
  }

  if (!gotHeader) {
    LOG(INFO) << "CshineImqmdGenerator: reached end of participant input file." << FairLogger::endl;
    return kFALSE;
  }

  Double_t b = 0.;
  auto itB = fBMap.find(evtId);
  if (itB != fBMap.end()) b = itB->second;

  // Event-level macroscopic target vertex and optional RP rotation
  Double_t vx = fVx + (fSigmaX > 0. ? gRandom->Gaus(0., fSigmaX) : 0.);
  Double_t vy = fVy + (fSigmaY > 0. ? gRandom->Gaus(0., fSigmaY) : 0.);
  Double_t vz = fVz + (fSigmaZ > 0. ? gRandom->Gaus(0., fSigmaZ) : 0.);

  Double_t phiRP = fRandomPhi ? gRandom->Uniform(0., TMath::TwoPi()) : 0.;
  Double_t cosPhi = TMath::Cos(phiRP);
  Double_t sinPhi = TMath::Sin(phiRP);

  FairMCEventHeader* evtHeader = primGen->GetEvent();
  if (evtHeader) {
    evtHeader->SetB(b);
    evtHeader->SetEventID(static_cast<UInt_t>(evtId));
    evtHeader->SetVertex(vx, vy, vz);
    evtHeader->SetRotZ(phiRP);
  }

  Int_t nRows = 0;
  Int_t added = 0;
  while (std::getline(fInputFile, line)) {
    if (line.empty() || line[0] == '#') continue;
    TokenizeLine(line, cols);
    if (cols.size() == 14) {
      // Next event header encountered: save for the next ReadEvent() call
      fPendingLine = line;
      fHasPendingLine = kTRUE;
      break;
    }
    if (cols.size() < 8 || cols.size() == 14) continue;
    ++nRows;

    // cols[0..2] are x, y, z [fm] (not used as macroscopic cm coordinates)
    Double_t px = std::atof(cols[3].c_str()); // GeV/c, Lab total momentum
    Double_t py = std::atof(cols[4].c_str());
    Double_t pz = std::atof(cols[5].c_str());
    Int_t tag   = std::atoi(cols[6].c_str());
    Int_t coNum = std::atoi(cols[7].c_str());

    if (fRandomPhi) {
      Double_t rx = px * cosPhi - py * sinPhi;
      Double_t ry = px * sinPhi + py * cosPhi;
      px = rx;
      py = ry;
    }

    if (tag == 1) {
      // Proton (co_num is parent mass number, NOT this particle's A)
      primGen->AddTrack(2212, px, py, pz, vx, vy, vz);
      ++added;
    } else if (tag == -1) {
      // Neutron (co_num is parent mass number, NOT this particle's A)
      primGen->AddTrack(2112, px, py, pz, vx, vy, vz);
      ++added;
    } else if (tag >= 100) {
      Int_t Z = tag - 100;
      Int_t A = coNum;
      if (Z == 0 && A >= 2) {
        // Pure neutron cluster: split into A free neutrons with momentum (p/A) each
        Double_t pxn = px / A;
        Double_t pyn = py / A;
        Double_t pzn = pz / A;
        for (Int_t k = 0; k < A; ++k) {
          primGen->AddTrack(2112, pxn, pyn, pzn, vx, vy, vz);
          ++added;
        }
      } else if (Z > 0 && A >= 1) {
        if (fOnlyNucleons) continue;
        Int_t pdg = (Z == 1 && A == 1) ? 2212 : (1000000000 + Z * 10000 + A * 10);
        primGen->AddTrack(pdg, px, py, pz, vx, vy, vz);
        ++added;
      }
    }
  }

  LOG(INFO) << "CshineImqmdGenerator [Lab]: Event " << evtId << " (b=" << b
            << " fm) injected " << added << " tracks from " << nRows << " rows."
            << FairLogger::endl;
  return kTRUE;
}

Bool_t CshineImqmdGenerator::ReadEventGeminiOutCM(FairPrimaryGenerator* primGen) {
  std::string line;
  Int_t nTracks = 0;
  Double_t b = 0.;
  Int_t evtId = 0;
  Bool_t gotHeader = kFALSE;

  // Read event header line: <nTracks> <b_fm> <evtId> ...
  while (std::getline(fInputFile, line)) {
    if (line.empty() || line[0] == '#') continue;
    std::istringstream iss(line);
    if (iss >> nTracks >> b >> evtId) {
      gotHeader = kTRUE;
      break;
    }
  }
  if (!gotHeader || nTracks < 0) {
    LOG(INFO) << "CshineImqmdGenerator: reached end of CM input file." << FairLogger::endl;
    return kFALSE;
  }

  // Event-level vertex (with optional Gaussian beam-spot/target smearing) and RP rotation
  Double_t vx = fVx + (fSigmaX > 0. ? gRandom->Gaus(0., fSigmaX) : 0.);
  Double_t vy = fVy + (fSigmaY > 0. ? gRandom->Gaus(0., fSigmaY) : 0.);
  Double_t vz = fVz + (fSigmaZ > 0. ? gRandom->Gaus(0., fSigmaZ) : 0.);

  Double_t phiRP = fRandomPhi ? gRandom->Uniform(0., TMath::TwoPi()) : 0.;
  Double_t cosPhi = TMath::Cos(phiRP);
  Double_t sinPhi = TMath::Sin(phiRP);

  FairMCEventHeader* evtHeader = primGen->GetEvent();
  if (evtHeader) {
    evtHeader->SetB(b);
    evtHeader->SetEventID(static_cast<UInt_t>(evtId));
    evtHeader->SetVertex(vx, vy, vz);
    evtHeader->SetRotZ(phiRP);
  }

  const Bool_t doBoost = (TMath::Abs(fBetaCM) > 1e-12 && TMath::Abs(fBetaCM) < 1.0);
  const Double_t gammaCM = doBoost ? (1.0 / TMath::Sqrt(1.0 - fBetaCM * fBetaCM)) : 1.0;
  TDatabasePDG* pdgDB = TDatabasePDG::Instance();

  auto boostAndInject = [&](Int_t pdg, Double_t massGeV, Double_t px, Double_t py, Double_t pz) {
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
  };

  Int_t added = 0;
  for (Int_t i = 0; i < nTracks; ++i) {
    if (!std::getline(fInputFile, line)) break;
    std::istringstream iss(line);
    Int_t Z = 0, N = 0;
    Double_t pxnMeV = 0., pynMeV = 0., pznMeV = 0.;
    if (!(iss >> Z >> N >> pxnMeV >> pynMeV >> pznMeV)) continue;

    Int_t A = Z + N;
    if (Z == 0 && N == 0) {
      if (pxnMeV == 0. && pynMeV == 0. && pznMeV == 0.) continue;
      boostAndInject(22, 0., pxnMeV * 1e-3, pynMeV * 1e-3, pznMeV * 1e-3);
      ++added;
    } else if (Z == 0 && N == 1) {
      TParticlePDG* p = pdgDB->GetParticle(2112);
      Double_t mN = p ? p->Mass() : 0.93956542;
      boostAndInject(2112, mN, pxnMeV * 1e-3, pynMeV * 1e-3, pznMeV * 1e-3);
      ++added;
    } else if (Z == 1 && N == 0) {
      TParticlePDG* p = pdgDB->GetParticle(2212);
      Double_t mP = p ? p->Mass() : 0.93827208;
      boostAndInject(2212, mP, pxnMeV * 1e-3, pynMeV * 1e-3, pznMeV * 1e-3);
      ++added;
    } else if (Z == 0 && N >= 2) {
      // Pure neutron cluster: input is already p/A, split into N free neutrons
      TParticlePDG* p = pdgDB->GetParticle(2112);
      Double_t mN = p ? p->Mass() : 0.93956542;
      for (Int_t k = 0; k < N; ++k) {
        boostAndInject(2112, mN, pxnMeV * 1e-3, pynMeV * 1e-3, pznMeV * 1e-3);
        ++added;
      }
    } else if (Z >= 1 && A >= 2) {
      if (fOnlyNucleons) continue;
      Int_t pdg = 1000000000 + Z * 10000 + A * 10;
      TParticlePDG* p = pdgDB->GetParticle(pdg);
      Double_t massGeV = p ? p->Mass() : (A * kAmuGeV);
      // Input columns are p/A [MeV/c]; multiply by A to obtain total fragment momentum [GeV/c]
      boostAndInject(pdg, massGeV, pxnMeV * 1e-3 * A, pynMeV * 1e-3 * A, pznMeV * 1e-3 * A);
      ++added;
    }
  }

  LOG(INFO) << "CshineImqmdGenerator [CM]: Event " << evtId << " (b=" << b
            << " fm, betaCM=" << fBetaCM << ") injected " << added << " / " << nTracks
            << " tracks." << FairLogger::endl;
  return kTRUE;
}

ClassImp(CshineImqmdGenerator)
