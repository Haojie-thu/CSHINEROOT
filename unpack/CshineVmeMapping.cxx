#include "CshineVmeMapping.h"
#include <fstream>
#include <sstream>
#include <iostream>

CshineVmeMapping::CshineVmeMapping() {}
CshineVmeMapping::~CshineVmeMapping() {}

Bool_t CshineVmeMapping::LoadFromFile(const char* filename) {
  std::ifstream fin(filename);
  if (!fin.is_open()) {
    std::cerr << "[ERROR] CshineVmeMapping: cannot open " << filename << std::endl;
    return kFALSE;
  }
  fMap.clear();
  fModTypeMap.clear();

  std::string line;
  while (std::getline(fin, line)) {
    if (line.empty() || line[0] == '#' || line[0] == '*') continue;
    std::istringstream iss(line);
    Int_t crate, geo, ch, detID, subLayer, subCh;
    std::string modStr, detStr;
    Double_t ped = 0., gain = 1.;
    if (!(iss >> crate >> geo >> modStr >> ch >> detStr >> detID >> subLayer >> subCh >> ped >> gain)) {
      continue;
    }

    CshineVmeMapEntry entry;
    if (modStr == "V775")       entry.modType = 1;
    else if (modStr == "V775N") entry.modType = 2;
    else if (modStr == "V1720") entry.modType = 3;
    else                        entry.modType = 0; // V785 default

    if (detStr == "SSD")          entry.detType = 1;
    else if (detStr == "GAMMA")   entry.detType = 2;
    else if (detStr == "NEUTRON") entry.detType = 3;
    else if (detStr == "T0")      entry.detType = 4;
    else if (detStr == "LS")      entry.detType = 5;
    else if (detStr == "VETO")    entry.detType = 6;
    else if (detStr == "MULTI")   entry.detType = 7;
    else                          entry.detType = 0;

    entry.detID    = detID;
    entry.subLayer = subLayer;
    entry.subCh    = subCh;
    entry.pedestal = ped;
    entry.gain     = gain;

    fMap[std::make_tuple(crate, geo, ch)] = entry;
    fModTypeMap[std::make_pair(crate, geo)] = entry.modType;
  }

  std::cout << "[INFO] CshineVmeMapping: loaded " << fMap.size()
            << " channel entries from " << filename << std::endl;
  return kTRUE;
}

Int_t CshineVmeMapping::GetModuleType(Int_t crate, Int_t geo) const {
  auto it = fModTypeMap.find(std::make_pair(crate, geo));
  return (it != fModTypeMap.end()) ? it->second : 0;
}

const CshineVmeMapEntry* CshineVmeMapping::Find(Int_t crate, Int_t geo, Int_t ch) const {
  auto it = fMap.find(std::make_tuple(crate, geo, ch));
  return (it != fMap.end()) ? &(it->second) : nullptr;
}
