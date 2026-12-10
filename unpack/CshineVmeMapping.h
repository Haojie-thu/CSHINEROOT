#ifndef CSHINEVMEMAPPING_H
#define CSHINEVMEMAPPING_H 1

#include "Rtypes.h"
#include <map>
#include <string>
#include <tuple>

struct CshineVmeMapEntry {
  Int_t    modType;  // 0=V785(ADC), 1=V775(TDC32), 2=V775N(TDC16), 3=V1720(FADC)
  Int_t    detType;  // 0=OTHER, 1=SSD, 2=GAMMA, 3=NEUTRON, 4=T0, 5=LS, 6=VETO, 7=MULTI
  Int_t    detID;    // SSD: tel(0..7); GAMMA: 0..14(Big), 16..71(Little); NEUTRON: 0..19
  Int_t    subLayer; // SSD: 1=L1, 2=L2F, 3=L2B, 4=CsI; GAMMA: 0=LowE/E, 1=HighE, 2=T; others: 0
  Int_t    subCh;    // SSD: strip(0..15) or CsI(0..8); others: 0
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
