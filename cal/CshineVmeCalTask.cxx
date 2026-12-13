#include "CshineVmeCalTask.h"
#include "CshineVmeRawHit.h"
#include "CshineAuxDigi.h"
#include "CshineSsdDigi.h"
#include "CshineGammaDigi.h"
#include "CshineNeutronDigi.h"

#include "FairRootManager.h"
#include "FairLogger.h"

#include "TClonesArray.h"
#include <map>
#include <tuple>
#include <utility>

CshineVmeCalTask::CshineVmeCalTask(const char* name)
  : FairTask(name), fCalFileName(""), fGammaLowESatThr(3800), fT0OffsetNs(0.),
    fRawHits(nullptr), fSsdDigis(nullptr), fGammaDigis(nullptr),
    fNeutronDigis(nullptr), fAuxDigis(nullptr) {}

CshineVmeCalTask::~CshineVmeCalTask() {
  delete fSsdDigis;
  delete fGammaDigis;
  delete fNeutronDigis;
  delete fAuxDigis;
}

InitStatus CshineVmeCalTask::Init() {
  FairRootManager* ioman = FairRootManager::Instance();
  if (!ioman) return kFATAL;

  fRawHits = static_cast<TClonesArray*>(ioman->GetObject("CshineVmeRawHit"));
  if (!fRawHits) {
    LOG(ERROR) << "CshineVmeCalTask: No CshineVmeRawHit branch found." << FairLogger::endl;
    return kERROR;
  }

  if (fCalFileName.IsNull() || !fMapping.LoadFromFile(fCalFileName.Data())) {
    LOG(ERROR) << "CshineVmeCalTask: Failed to load calibration/mapping file "
               << fCalFileName.Data() << FairLogger::endl;
    return kERROR;
  }

  fSsdDigis     = new TClonesArray("CshineSsdDigi");
  fGammaDigis   = new TClonesArray("CshineGammaDigi");
  fNeutronDigis = new TClonesArray("CshineNeutronDigi");
  fAuxDigis     = new TClonesArray("CshineAuxDigi");

  ioman->Register("CshineSsdDigi",     "CshineSsd",     fSsdDigis,     kTRUE);
  ioman->Register("CshineGammaDigi",   "CshineGamma",   fGammaDigis,   kTRUE);
  ioman->Register("CshineNeutronDigi", "CshineNeutron", fNeutronDigis, kTRUE);
  ioman->Register("CshineAuxDigi",     "CshineAux",     fAuxDigis,     kTRUE);

  LOG(INFO) << "CshineVmeCalTask initialized with " << fMapping.GetNEntries()
            << " channels from " << fCalFileName.Data() << FairLogger::endl;
  return kSUCCESS;
}

void CshineVmeCalTask::Exec(Option_t*) {
  fSsdDigis->Clear("C");
  fGammaDigis->Clear("C");
  fNeutronDigis->Clear("C");
  fAuxDigis->Clear("C");
  if (!fRawHits) return;

  struct CalAcc {
    Bool_t   hasAdc   = kFALSE;
    Bool_t   hasTdc   = kFALSE;
    Bool_t   hasHighE = kFALSE;
    Int_t    adc      = -1;
    Int_t    tdc      = -1;
    Int_t    adcHighE = -1;
    Double_t valE     = 0.;
    Double_t valHighE = 0.;
    Double_t valT     = -9999.;
    Int_t    fadcAmp    = 0;
    Double_t fadcQShort = 0.;
    Double_t fadcQLong  = 0.;
  };
  std::map<std::tuple<Int_t, Int_t, Int_t>, CalAcc> ssdAcc;
  std::map<Int_t, CalAcc> gammaAcc;
  std::map<Int_t, CalAcc> neutronAcc;
  std::map<std::pair<Int_t, Int_t>, CalAcc> auxAcc;

  Int_t nRaw = fRawHits->GetEntriesFast();
  for (Int_t i = 0; i < nRaw; ++i) {
    CshineVmeRawHit* rh = static_cast<CshineVmeRawHit*>(fRawHits->At(i));
    if (!rh) continue;
    const CshineVmeMapEntry* m = fMapping.Find(rh->GetCrateID(), rh->GetGeo(), rh->GetChannel());
    if (!m) continue;

    Int_t val = rh->GetValue();
    Double_t physVal = (static_cast<Double_t>(val) - m->pedestal) * m->gain;

    if (m->modType == 3) {
      if (m->detType >= 4) {
        auto& a = auxAcc[std::make_pair(m->detType, m->detID)];
        a.fadcAmp    = val;
        a.fadcQShort = rh->GetQShort();
        a.fadcQLong  = rh->GetQLong();
      }
      continue;
    }

    if (m->detType == 1) {
      auto& a = ssdAcc[std::make_tuple(m->detID, m->subLayer, m->subCh)];
      if (m->modType == 0) { a.hasAdc = kTRUE; a.adc = val; a.valE = physVal; }
      else                 { a.hasTdc = kTRUE; a.tdc = val; a.valT = physVal - fT0OffsetNs; }
    } else if (m->detType == 2) {
      auto& a = gammaAcc[m->detID];
      if (m->modType == 0 && m->subLayer == 0)      { a.hasAdc = kTRUE;   a.adc = val;      a.valE = physVal; }
      else if (m->modType == 0 && m->subLayer == 1) { a.hasHighE = kTRUE; a.adcHighE = val; a.valHighE = physVal; }
      else if (m->modType != 0)                     { a.hasTdc = kTRUE;   a.tdc = val;      a.valT = physVal - fT0OffsetNs; }
    } else if (m->detType == 3) {
      auto& a = neutronAcc[m->detID];
      if (m->modType == 0) { a.hasAdc = kTRUE; a.adc = val; a.valE = physVal; }
      else                 { a.hasTdc = kTRUE; a.tdc = val; a.valT = physVal - fT0OffsetNs; }
    } else if (m->detType >= 4) {
      auto& a = auxAcc[std::make_pair(m->detType, m->detID)];
      if (m->modType == 0) { a.hasAdc = kTRUE; a.adc = val; a.valE = physVal; }
      else                 { a.hasTdc = kTRUE; a.tdc = val; a.valT = physVal - fT0OffsetNs; }
    }
  }

  for (const auto& kv : ssdAcc) {
    new ((*fSsdDigis)[fSsdDigis->GetEntriesFast()]) CshineSsdDigi(
      std::get<0>(kv.first), std::get<1>(kv.first), std::get<2>(kv.first),
      kv.second.valE, kv.second.valT, kv.second.adc, kv.second.tdc);
  }
  for (const auto& kv : gammaAcc) {
    const CalAcc& a = kv.second;
    Bool_t useHighE = a.hasHighE && (!a.hasAdc || a.adc >= fGammaLowESatThr);
    new ((*fGammaDigis)[fGammaDigis->GetEntriesFast()]) CshineGammaDigi(
      kv.first, useHighE ? a.valHighE : a.valE, a.valT,
      useHighE ? a.adcHighE : a.adc, a.tdc);
  }
  for (const auto& kv : neutronAcc) {
    Int_t wallID = kv.first / 20;
    new ((*fNeutronDigis)[fNeutronDigis->GetEntriesFast()]) CshineNeutronDigi(
      wallID, kv.first, 0.0, kv.second.valE, kv.second.valT, kv.second.adc, kv.second.tdc);
  }
  for (const auto& kv : auxAcc) {
    const CalAcc& a = kv.second;
    new ((*fAuxDigis)[fAuxDigis->GetEntriesFast()]) CshineAuxDigi(
      kv.first.first, kv.first.second, a.valE, a.valT, a.adc, a.tdc,
      a.fadcAmp, a.fadcQShort, a.fadcQLong);
  }
}

ClassImp(CshineVmeCalTask)
