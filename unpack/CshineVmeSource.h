#ifndef CSHINEVMESOURCE_H
#define CSHINEVMESOURCE_H 1

#include "FairSource.h"
#include "CshineVmeMapping.h"
#include "TString.h"
#include <fstream>
#include <vector>

class TClonesArray;

// FairSource for 2024 RIBLL1 CSHINE raw VME binary stream:
//   - 1024-byte ASCII file header
//   - Event delimiter: 0xFFFFFFFF
//   - Per event: [event_counter] { [0xFFFF0000] [crate_id] [6 header words] [CAEN CBLT 32-bit words...] }*
class CshineVmeSource : public FairSource {
 public:
  CshineVmeSource();
  CshineVmeSource(const char* rawFile, const char* mapFile = "");
  virtual ~CshineVmeSource();

  void SetInputFile(const char* rawFile) { fRawFileName = rawFile; }
  void SetMappingFile(const char* mapFile) { fMapFileName = mapFile; }
  void SetRunId(Int_t runId) { fRunId = runId; }
  void SetGammaLowESatThreshold(Int_t adcThr) { fGammaLowESatThr = adcThr; }
  void SetDirectDigi(Bool_t flag = kTRUE) { fDirectDigi = flag; }

  virtual Bool_t Init();
  virtual Int_t  ReadEvent(UInt_t evtId = 0);
  virtual void   Close();
  virtual void   Reset();

  virtual Source_Type GetSourceType() { return kONLINE; }
  virtual void SetParUnpackers() {}
  virtual Bool_t InitUnpackers() { return kTRUE; }
  virtual Bool_t ReInitUnpackers() { return kTRUE; }

  virtual Int_t  CheckMaxEventNo(Int_t /*evt*/ = 0) { return -1; }
  virtual void   ReadBranchEvent(const char* /*BrName*/) {}
  virtual void   ReadBranchEvent(const char* /*BrName*/, Int_t /*Entry*/) {}
  virtual void   FillEventHeader(FairEventHeader* feh);

 private:
  Bool_t DecodeEventBuffer(const std::vector<UInt_t>& buf);

  static const UInt_t kEventHeader   = 0xFFFFFFFFu;
  static const UInt_t kCrateHeader   = 0xFFFF0000u;
  static const Int_t  kFileHeaderLen = 1024;

  TString          fRawFileName;
  TString          fMapFileName;
  std::ifstream    fInFile;  //!
  CshineVmeMapping fMapping; //!

  Int_t         fRunId;
  Int_t         fGammaLowESatThr;
  Bool_t        fDirectDigi;
  UInt_t        fCurrentEvtCounter;
  UInt_t        fEventsRead;
  TClonesArray* fRawHits;
  TClonesArray* fSsdDigis;
  TClonesArray* fGammaDigis;
  TClonesArray* fNeutronDigis;
  TClonesArray* fAuxDigis;

  CshineVmeSource(const CshineVmeSource&);
  CshineVmeSource& operator=(const CshineVmeSource&);

  ClassDef(CshineVmeSource, 1)
};

#endif
