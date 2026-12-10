#include "CshineImqmdGenerator.h"
#include "FairPrimaryGenerator.h"
#include "FairLogger.h"

#include <sstream>
#include <string>
#include <iostream>

CshineImqmdGenerator::CshineImqmdGenerator()
  : FairGenerator("CshineImqmdGenerator", "ImQMD+GEMINI Event Generator"),
    fFileName(""), fOnlyNucleons(kFALSE), fVx(0.), fVy(0.), fVz(0.) {}

CshineImqmdGenerator::CshineImqmdGenerator(const char* fileName)
  : FairGenerator("CshineImqmdGenerator", "ImQMD+GEMINI Event Generator"),
    fFileName(fileName), fOnlyNucleons(kFALSE), fVx(0.), fVy(0.), fVz(0.) {}

CshineImqmdGenerator::~CshineImqmdGenerator() {
  if (fInputFile.is_open()) fInputFile.close();
}

Bool_t CshineImqmdGenerator::Init() {
  fInputFile.open(fFileName.Data());
  if (!fInputFile.is_open()) {
    LOG(FATAL) << "CshineImqmdGenerator: cannot open " << fFileName.Data() << FairLogger::endl;
    return kFALSE;
  }
  LOG(INFO) << "CshineImqmdGenerator opened " << fFileName.Data() << FairLogger::endl;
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

  // Read event header line
  while (std::getline(fInputFile, line)) {
    if (line.empty() || line[0] == '#') continue;
    std::istringstream iss(line);
    if (iss >> nTracks >> b >> evtId) break;
  }
  if (fInputFile.eof() || nTracks <= 0) {
    LOG(INFO) << "CshineImqmdGenerator: reached end of input file." << FairLogger::endl;
    return kFALSE;
  }

  Int_t added = 0;
  for (Int_t i = 0; i < nTracks; ++i) {
    if (!std::getline(fInputFile, line)) break;
    std::istringstream iss(line);
    Int_t Z = 0, N = 0;
    Double_t pxMeV = 0., pyMeV = 0., pzMeV = 0.;
    if (!(iss >> Z >> N >> pxMeV >> pyMeV >> pzMeV)) continue;

    Int_t A = Z + N;
    if (A <= 0) continue;

    Int_t pdg = 0;
    if (Z == 0 && N == 1)      pdg = 2112; // neutron
    else if (Z == 1 && N == 0) pdg = 2212; // proton
    else {
      if (fOnlyNucleons) continue;
      // Standard PDG ion code: 10LZZZAAAI (L=0, I=0)
      pdg = 1000000000 + Z * 10000 + A * 10;
    }

    primGen->AddTrack(pdg, pxMeV * 1e-3, pyMeV * 1e-3, pzMeV * 1e-3, fVx, fVy, fVz);
    ++added;
  }

  LOG(INFO) << "CshineImqmdGenerator: Event " << evtId << " (b=" << b
            << " fm) injected " << added << " / " << nTracks << " tracks." << FairLogger::endl;
  return kTRUE;
}

ClassImp(CshineImqmdGenerator)
