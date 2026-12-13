#include "CshineVmeSource.h"
#include "CshineVmeRawHit.h"
#include "CshineAuxDigi.h"
#include "CshineSsdDigi.h"
#include "CshineGammaDigi.h"
#include "CshineNeutronDigi.h"

#include "FairRootManager.h"
#include "FairEventHeader.h"
#include "FairLogger.h"

#include "TClonesArray.h"
#include <cmath>
#include <map>
#include <tuple>
#include <utility>
#include <iostream>

CshineVmeSource::CshineVmeSource()
  : FairSource(), fRawFileName(""), fMapFileName(""),
    fRunId(2024), fGammaLowESatThr(3800), fDirectDigi(kTRUE),
    fCurrentEvtCounter(0), fEventsRead(0),
    fRawHits(nullptr), fSsdDigis(nullptr), fGammaDigis(nullptr),
    fNeutronDigis(nullptr), fAuxDigis(nullptr) {}

CshineVmeSource::CshineVmeSource(const char* rawFile, const char* mapFile)
  : FairSource(), fRawFileName(rawFile), fMapFileName(mapFile),
    fRunId(2024), fGammaLowESatThr(3800), fDirectDigi(kTRUE),
    fCurrentEvtCounter(0), fEventsRead(0),
    fRawHits(nullptr), fSsdDigis(nullptr), fGammaDigis(nullptr),
    fNeutronDigis(nullptr), fAuxDigis(nullptr) {}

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
  fRawHits = new TClonesArray("CshineVmeRawHit");
  ioman->Register("CshineVmeRawHit", "CshineVme", fRawHits, kTRUE);
  if (fDirectDigi) {
    fSsdDigis     = new TClonesArray("CshineSsdDigi");
    fGammaDigis   = new TClonesArray("CshineGammaDigi");
    fNeutronDigis = new TClonesArray("CshineNeutronDigi");
    fAuxDigis     = new TClonesArray("CshineAuxDigi");
    ioman->Register("CshineSsdDigi",     "CshineSsd",     fSsdDigis,     kTRUE);
    ioman->Register("CshineGammaDigi",   "CshineGamma",   fGammaDigis,   kTRUE);
    ioman->Register("CshineNeutronDigi", "CshineNeutron", fNeutronDigis, kTRUE);
    ioman->Register("CshineAuxDigi",     "CshineAux",     fAuxDigis,     kTRUE);
  }

  LOG(INFO) << "CshineVmeSource initialized for " << fRawFileName.Data()
            << " (runId=" << fRunId << ")" << FairLogger::endl;
  return kTRUE;
}

void CshineVmeSource::Reset() {
  if (fRawHits)      fRawHits->Clear("C");
  if (fSsdDigis)     fSsdDigis->Clear("C");
  if (fGammaDigis)   fGammaDigis->Clear("C");
  if (fNeutronDigis) fNeutronDigis->Clear("C");
  if (fAuxDigis)     fAuxDigis->Clear("C");
}

void CshineVmeSource::Close() {
  if (fInFile.is_open()) fInFile.close();
}

void CshineVmeSource::FillEventHeader(FairEventHeader* feh) {
  if (feh) {
    feh->SetRunId(fRunId);
    feh->SetMCEntryNumber(fCurrentEvtCounter);
  }
}

Int_t CshineVmeSource::ReadEvent(UInt_t /*evtId*/) {
  Reset();
  if (!fInFile.good() || fInFile.eof()) return 1;

  static const size_t kMaxEventWords = 524288;
  std::vector<UInt_t> evtBuf;
  evtBuf.reserve(1024);
  UInt_t word = 0;
  while (fInFile.read(reinterpret_cast<char*>(&word), sizeof(UInt_t))) {
    if (word == kEventHeader) break;
    evtBuf.push_back(word);
    if (evtBuf.size() >= kMaxEventWords) {
      LOG(WARNING) << "CshineVmeSource: event buffer exceeded " << kMaxEventWords
                   << " words; resynchronizing to next 0xFFFFFFFF marker." << FairLogger::endl;
      while (fInFile.read(reinterpret_cast<char*>(&word), sizeof(UInt_t))) {
        if (word == kEventHeader) break;
      }
      break;
    }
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
    Bool_t   hasAdc     = kFALSE;
    Bool_t   hasTdc     = kFALSE;
    Bool_t   hasHighE   = kFALSE;
    Int_t    adc        = -1;
    Int_t    tdc        = -1;
    Int_t    adcHighE   = -1;
    Double_t valE       = 0.;
    Double_t valHighE   = 0.;
    Double_t valT       = -9999.;
    Int_t    fadcAmp    = 0;
    Double_t fadcQShort = 0.;
    Double_t fadcQLong  = 0.;
  };
  std::map<std::tuple<Int_t, Int_t, Int_t>, DigiAcc> ssdAcc;
  std::map<Int_t, DigiAcc> gammaAcc;
  std::map<Int_t, DigiAcc> neutronAcc;
  std::map<std::pair<Int_t, Int_t>, DigiAcc> auxAcc; // (detType, detID) for T0/LS/VETO/MULTI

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
            std::vector<Double_t> samples;
            samples.reserve(wordsPerCh * 2);
            for (UInt_t j = 0; j < wordsPerCh && dPos < idx + totalSize; ++j, ++dPos) {
              UInt_t dw = buf[dPos];
              samples.push_back(static_cast<Double_t>(dw & 0xFFFu));
              samples.push_back(static_cast<Double_t>((dw >> 16) & 0xFFFu));
            }
            Int_t amp = 0;
            Double_t qShort = 0., qLong = 0.;
            if (!samples.empty()) {
              size_t nBase = (samples.size() < 16) ? samples.size() : 16;
              Double_t baseline = 0.;
              for (size_t s = 0; s < nBase; ++s) baseline += samples[s];
              baseline /= static_cast<Double_t>(nBase);

              // Detect dominant polarity (V1720 PMT pulses are typically negative-going)
              Double_t maxDev = 0., signedDev = 0.;
              size_t peakIdx = 0;
              for (size_t s = 0; s < samples.size(); ++s) {
                Double_t d = samples[s] - baseline;
                if (std::fabs(d) > maxDev) {
                  maxDev = std::fabs(d);
                  signedDev = d;
                  peakIdx = s;
                }
              }
              Double_t pol = (signedDev < 0.) ? -1.0 : 1.0;
              amp = static_cast<Int_t>(maxDev + 0.5);

              size_t iStart = (peakIdx > 4) ? (peakIdx - 4) : 0;
              size_t iShortEnd = (peakIdx + 12 < samples.size()) ? (peakIdx + 12) : samples.size();
              size_t iLongEnd  = (peakIdx + 80 < samples.size()) ? (peakIdx + 80) : samples.size();
              for (size_t s = iStart; s < iLongEnd; ++s) {
                Double_t v = pol * (samples[s] - baseline);
                if (v > 0.) {
                  qLong += v;
                  if (s < iShortEnd) qShort += v;
                }
              }
            }
            Int_t rIdx = fRawHits->GetEntriesFast();
            new ((*fRawHits)[rIdx]) CshineVmeRawHit(fCurrentEvtCounter, crateID, geo, 3, c, amp, kFALSE, kFALSE, qShort, qLong);

            const CshineVmeMapEntry* m = fMapping.Find(crateID, geo, c);
            if (m && m->detType >= 4) {
              auto& a = auxAcc[std::make_pair(m->detType, m->detID)];
              a.fadcAmp    = amp;
              a.fadcQShort = qShort;
              a.fadcQLong  = qLong;
            }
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
            if (m->modType == 0) { a.hasAdc = kTRUE; a.adc = val; a.valE = physVal; }
            else                 { a.hasTdc = kTRUE; a.tdc = val; a.valT = physVal; }
          } else if (m->detType == 2) { // GAMMA (dual-gain LowE/HighE + TDC)
            auto& a = gammaAcc[m->detID];
            if (m->modType == 0 && m->subLayer == 0)      { a.hasAdc = kTRUE; a.adc = val; a.valE = physVal; }
            else if (m->modType == 0 && m->subLayer == 1) { a.hasHighE = kTRUE; a.adcHighE = val; a.valHighE = physVal; }
            else if (m->modType != 0)                     { a.hasTdc = kTRUE; a.tdc = val; a.valT = physVal; }
          } else if (m->detType == 3) { // NEUTRON
            auto& a = neutronAcc[m->detID];
            if (m->modType == 0) { a.hasAdc = kTRUE; a.adc = val; a.valE = physVal; }
            else                 { a.hasTdc = kTRUE; a.tdc = val; a.valT = physVal; }
          } else if (m->detType >= 4) { // T0 (4), LS (5), VETO (6), MULTI (7)
            auto& a = auxAcc[std::make_pair(m->detType, m->detID)];
            if (m->modType == 0) { a.hasAdc = kTRUE; a.adc = val; a.valE = physVal; }
            else                 { a.hasTdc = kTRUE; a.tdc = val; a.valT = physVal; }
          }
        }
      }
    }
  }

  if (!fDirectDigi) return kTRUE;

  for (const auto& kv : ssdAcc) {
    Int_t idxOut = fSsdDigis->GetEntriesFast();
    new ((*fSsdDigis)[idxOut]) CshineSsdDigi(
      std::get<0>(kv.first), std::get<1>(kv.first), std::get<2>(kv.first),
      kv.second.valE, kv.second.valT, kv.second.adc, kv.second.tdc);
  }
  for (const auto& kv : gammaAcc) {
    const DigiAcc& a = kv.second;
    // Prefer LowE channel unless absent or approaching ADC saturation, in which case fall back to HighE
    Bool_t useHighE = a.hasHighE && (!a.hasAdc || a.adc >= fGammaLowESatThr);
    Double_t eOut   = useHighE ? a.valHighE : a.valE;
    Int_t    adcOut = useHighE ? a.adcHighE : a.adc;
    Int_t idxOut = fGammaDigis->GetEntriesFast();
    new ((*fGammaDigis)[idxOut]) CshineGammaDigi(
      kv.first, eOut, a.valT, adcOut, a.tdc);
  }
  for (const auto& kv : neutronAcc) {
    Int_t idxOut = fNeutronDigis->GetEntriesFast();
    Int_t wallID = kv.first / 20;
    new ((*fNeutronDigis)[idxOut]) CshineNeutronDigi(
      wallID, kv.first, 0.0, kv.second.valE, kv.second.valT, kv.second.adc, kv.second.tdc);
  }
  for (const auto& kv : auxAcc) {
    const DigiAcc& a = kv.second;
    Int_t idxOut = fAuxDigis->GetEntriesFast();
    new ((*fAuxDigis)[idxOut]) CshineAuxDigi(
      kv.first.first, kv.first.second, a.valE, a.valT, a.adc, a.tdc,
      a.fadcAmp, a.fadcQShort, a.fadcQLong);
  }

  return kTRUE;
}

ClassImp(CshineVmeSource)
