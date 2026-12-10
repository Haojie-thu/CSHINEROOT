#include "CshineVmeSource.h"
#include "CshineVmeRawHit.h"
#include "CshineSsdDigi.h"
#include "CshineGammaDigi.h"
#include "CshineNeutronDigi.h"

#include "FairRootManager.h"
#include "FairEventHeader.h"
#include "FairLogger.h"

#include "TClonesArray.h"
#include <map>
#include <tuple>
#include <iostream>

CshineVmeSource::CshineVmeSource()
  : FairSource(), fRawFileName(""), fMapFileName(""),
    fCurrentEvtCounter(0), fEventsRead(0),
    fRawHits(nullptr), fSsdDigis(nullptr), fGammaDigis(nullptr), fNeutronDigis(nullptr) {}

CshineVmeSource::CshineVmeSource(const char* rawFile, const char* mapFile)
  : FairSource(), fRawFileName(rawFile), fMapFileName(mapFile),
    fCurrentEvtCounter(0), fEventsRead(0),
    fRawHits(nullptr), fSsdDigis(nullptr), fGammaDigis(nullptr), fNeutronDigis(nullptr) {}

CshineVmeSource::~CshineVmeSource() {
  Close();
}

Bool_t CshineVmeSource::Init() {
  if (!fMapFileName.IsNull()) {
    fMapping.LoadFromFile(fMapFileName.Data());
  }

  fInFile.open(fRawFileName.Data(), std::ios::binary);
  if (!fInFile.is_open()) {
    LOG(ERROR) << "CshineVmeSource: failed to open raw VME binary file " << fRawFileName.Data() << FairLogger::endl;
    return kFALSE;
  }

  std::vector<char> header(kFileHeaderLen, 0);
  fInFile.read(header.data(), kFileHeaderLen);
  UInt_t firstMark = 0;
  fInFile.read(reinterpret_cast<char*>(&firstMark), sizeof(UInt_t));
  if (!fInFile.good() || firstMark != kEventHeader) {
    LOG(ERROR) << "CshineVmeSource: invalid RIBLL1 VME binary header (expected 0xFFFFFFFF, got 0x"
               << std::hex << firstMark << std::dec << ")" << FairLogger::endl;
    return kFALSE;
  }

  FairRootManager* ioman = FairRootManager::Instance();
  fRawHits      = new TClonesArray("CshineVmeRawHit");
  fSsdDigis     = new TClonesArray("CshineSsdDigi");
  fGammaDigis   = new TClonesArray("CshineGammaDigi");
  fNeutronDigis = new TClonesArray("CshineNeutronDigi");

  ioman->Register("CshineVmeRawHit",   "CshineVme",     fRawHits,      kTRUE);
  ioman->Register("CshineSsdDigi",     "CshineSsd",     fSsdDigis,     kTRUE);
  ioman->Register("CshineGammaDigi",   "CshineGamma",   fGammaDigis,   kTRUE);
  ioman->Register("CshineNeutronDigi", "CshineNeutron", fNeutronDigis, kTRUE);

  LOG(INFO) << "CshineVmeSource initialized for " << fRawFileName.Data() << FairLogger::endl;
  return kTRUE;
}

void CshineVmeSource::Reset() {
  if (fRawHits)      fRawHits->Clear();
  if (fSsdDigis)     fSsdDigis->Clear();
  if (fGammaDigis)   fGammaDigis->Clear();
  if (fNeutronDigis) fNeutronDigis->Clear();
}

void CshineVmeSource::Close() {
  if (fInFile.is_open()) fInFile.close();
}

void CshineVmeSource::FillEventHeader(FairEventHeader* feh) {
  if (feh) {
    feh->SetRunId(2024);
    feh->SetMCEntryNumber(fCurrentEvtCounter);
  }
}

Int_t CshineVmeSource::ReadEvent(UInt_t /*evtId*/) {
  Reset();
  if (!fInFile.good() || fInFile.eof()) return 1;

  std::vector<UInt_t> evtBuf;
  evtBuf.reserve(1024);
  UInt_t word = 0;
  while (fInFile.read(reinterpret_cast<char*>(&word), sizeof(UInt_t))) {
    if (word == kEventHeader) break;
    evtBuf.push_back(word);
    if (evtBuf.size() > 65536) break; // accommodate V1720 waveforms safely
  }

  if (evtBuf.empty()) return 1;

  DecodeEventBuffer(evtBuf);
  ++fEventsRead;
  return 0;
}

Bool_t CshineVmeSource::DecodeEventBuffer(const std::vector<UInt_t>& buf) {
  const size_t nWords = buf.size();
  if (nWords < 9) return kFALSE;

  fCurrentEvtCounter = buf[0];
  size_t idx = 1;

  struct DigiAcc {
    Int_t    adc = 0;
    Int_t    tdc = 0;
    Double_t valE = 0.;
    Double_t valT = 0.;
  };
  std::map<std::tuple<Int_t, Int_t, Int_t>, DigiAcc> ssdAcc;
  std::map<Int_t, DigiAcc> gammaAcc;
  std::map<Int_t, DigiAcc> neutronAcc;

  while (idx < nWords) {
    if (buf[idx] != kCrateHeader) {
      ++idx;
      continue;
    }
    if (idx + 8 > nWords) break;
    Int_t crateID = static_cast<Int_t>(buf[idx + 1]);
    idx += 8; // skip Crate_Header + crateID + 6 header words

    while (idx < nWords && buf[idx] != kCrateHeader && buf[idx] != kEventHeader) {
      UInt_t w = buf[idx];

      // Handle CAEN V1720 FADC waveform block in Crate 3:
      // 4-word header with (header_1 >> 28) == 0xA, total_size = header_1 & 0x0FFFFFFF
      if (crateID == 3 && ((w >> 28) == 0xAu) && (idx + 4 <= nWords)) {
        UInt_t h1 = buf[idx];
        UInt_t h2 = buf[idx + 1];
        UInt_t totalSize = h1 & 0x0FFFFFFFu;
        if (totalSize >= 4 && (idx + totalSize) <= nWords) {
          Int_t geo = static_cast<Int_t>((h2 >> 27) & 0x1Fu);
          UInt_t chMask = h2 & 0xFFu;
          Int_t nActive = 0;
          for (Int_t c = 0; c < 8; ++c) if (chMask & (1u << c)) ++nActive;
          UInt_t dataWords = totalSize - 4;
          UInt_t wordsPerCh = (nActive > 0) ? (dataWords / nActive) : 0;
          size_t dPos = idx + 4;
          for (Int_t c = 0; c < 8; ++c) {
            if (!(chMask & (1u << c))) continue;
            UInt_t minSample = 0xFFFFu, maxSample = 0;
            for (UInt_t j = 0; j < wordsPerCh && dPos < idx + totalSize; ++j, ++dPos) {
              UInt_t dw = buf[dPos];
              UInt_t s0 = dw & 0xFFFu;
              UInt_t s1 = (dw >> 16) & 0xFFFu;
              if (s0 < minSample) minSample = s0;
              if (s0 > maxSample) maxSample = s0;
              if (s1 < minSample) minSample = s1;
              if (s1 > maxSample) maxSample = s1;
            }
            Int_t amp = (maxSample >= minSample) ? static_cast<Int_t>(maxSample - minSample) : 0;
            Int_t rIdx = fRawHits->GetEntriesFast();
            new ((*fRawHits)[rIdx]) CshineVmeRawHit(fCurrentEvtCounter, crateID, geo, 3, c, amp, kFALSE, kFALSE);
          }
          idx += totalSize;
          continue;
        }
      }

      // Standard CAEN V775 / V775N / V785 CBLT 32-bit word
      ++idx;
      Int_t geo   = static_cast<Int_t>((w >> 27) & 0x1Fu);
      Int_t wType = static_cast<Int_t>((w >> 24) & 0x7u);

      if (wType == 0) {
        Int_t modType = fMapping.GetModuleType(crateID, geo);
        Int_t ch = (modType == 2) ? static_cast<Int_t>((w >> 17) & 0xFu)   // V775N (16 ch)
                                  : static_cast<Int_t>((w >> 16) & 0x1Fu); // V775/V785 (32 ch)
        Int_t val   = static_cast<Int_t>(w & 0xFFFu);
        Bool_t ov   = ((w >> 12) & 0x1u) != 0;
        Bool_t un   = ((w >> 13) & 0x1u) != 0;
        Bool_t validBit = ((w >> 14) & 0x1u) != 0;

        // Match official TModV775/V775N/V785 validity filtering
        Bool_t isValid = (!un && !ov);
        if (modType == 1 || modType == 2) {
          isValid = isValid && validBit;
        }
        if (!isValid) continue;

        Int_t rIdx = fRawHits->GetEntriesFast();
        new ((*fRawHits)[rIdx]) CshineVmeRawHit(fCurrentEvtCounter, crateID, geo, modType, ch, val, un, ov);

        const CshineVmeMapEntry* m = fMapping.Find(crateID, geo, ch);
        if (m) {
          Double_t physVal = (static_cast<Double_t>(val) - m->pedestal) * m->gain;
          if (m->detType == 1) { // SSD
            auto& a = ssdAcc[std::make_tuple(m->detID, m->subLayer, m->subCh)];
            if (m->modType == 0) { a.adc = val; a.valE = physVal; }
            else                 { a.tdc = val; a.valT = physVal; }
          } else if (m->detType == 2) { // GAMMA (use LowE/main E channel for energy, TDC for time)
            auto& a = gammaAcc[m->detID];
            if (m->modType == 0 && m->subLayer == 0) { a.adc = val; a.valE = physVal; }
            else if (m->modType != 0)                { a.tdc = val; a.valT = physVal; }
          } else if (m->detType == 3) { // NEUTRON
            auto& a = neutronAcc[m->detID];
            if (m->modType == 0) { a.adc = val; a.valE = physVal; }
            else                 { a.tdc = val; a.valT = physVal; }
          }
        }
      }
    }
  }

  for (const auto& kv : ssdAcc) {
    Int_t idxOut = fSsdDigis->GetEntriesFast();
    new ((*fSsdDigis)[idxOut]) CshineSsdDigi(
      std::get<0>(kv.first), std::get<1>(kv.first), std::get<2>(kv.first),
      kv.second.valE, kv.second.valT, kv.second.adc, kv.second.tdc);
  }
  for (const auto& kv : gammaAcc) {
    Int_t idxOut = fGammaDigis->GetEntriesFast();
    new ((*fGammaDigis)[idxOut]) CshineGammaDigi(
      kv.first, kv.second.valE, kv.second.valT, kv.second.adc, kv.second.tdc);
  }
  for (const auto& kv : neutronAcc) {
    Int_t idxOut = fNeutronDigis->GetEntriesFast();
    Int_t wallID = kv.first / 20;
    new ((*fNeutronDigis)[idxOut]) CshineNeutronDigi(
      wallID, kv.first, 0.0, kv.second.valE, kv.second.valT, kv.second.adc, kv.second.tdc);
  }

  return kTRUE;
}

ClassImp(CshineVmeSource)
