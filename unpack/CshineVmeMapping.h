#ifndef CSHINEVMEMAPPING_H
#define CSHINEVMEMAPPING_H 1

#include "Rtypes.h"
#include <map>
#include <string>
#include <tuple>

struct CshineVmeMapEntry {
  Int_t    modType;  // 0=V785(ADC), 1=V775(TDC32), 2=V775N(TDC16)
  Int_t    detType;  // 0=OTHER, 1=SSD, 2=GAMMA, 3=NEUTRON
  Int_t    detID;    // SSD: telID (0..11); Gamma: crystalID (0..15); Neutron: unitID (0..59)
  Int_t    subLayer; // SSD: 1=L1, 2=L2F, 3=L2B, 4=CsI; others: 0
  Int_t    subCh;    // SSD: strip/CsI id; others: 0
  Double_t pedestal;
  Double_t gain;
};

class CshineVmeMapping {
 public:
  CshineVmeMapping();
  ~CshineVmeMapping();

  Bool_t LoadFromFile(const char* filename);
  Int_t  GetModuleType(Int_t crate, Int_t geo) const;
  const CshineVmeMapEntry* Find(Int_t crate, Int_t geo, Int_t ch) const;
  Int_t  GetNEntries() const { return static_cast<Int_t>(fMap.size()); }

 private:
  std::map<std::tuple<Int_t, Int_t, Int_t>, CshineVmeMapEntry> fMap;
  std::map<std::pair<Int_t, Int_t>, Int_t> fModTypeMap;
};

#endif
