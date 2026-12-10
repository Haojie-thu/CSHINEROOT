#ifndef CSHINEIMQMDGENERATOR_H
#define CSHINEIMQMDGENERATOR_H 1

#include "FairGenerator.h"
#include "TString.h"
#include <fstream>

class FairPrimaryGenerator;

// FairGenerator reading ImQMD + GEMINI ASCII output files:
//   Event header line: <nParticles> <impactParam_fm> <eventID> ...
//   Particle lines:    <Z> <N> <px_MeVc> <py_MeVc> <pz_MeVc> ...
class CshineImqmdGenerator : public FairGenerator {
 public:
  CshineImqmdGenerator();
  CshineImqmdGenerator(const char* fileName);
  virtual ~CshineImqmdGenerator();

  void SetInputFile(const char* fileName) { fFileName = fileName; }
  void SetOnlyNucleons(Bool_t flag = kTRUE) { fOnlyNucleons = flag; }
  void SetVertex(Double_t vx, Double_t vy, Double_t vz) { fVx = vx; fVy = vy; fVz = vz; }

  virtual Bool_t Init();
  virtual Bool_t ReadEvent(FairPrimaryGenerator* primGen);

 private:
  TString       fFileName;
  std::ifstream fInputFile; //!
  Bool_t        fOnlyNucleons; // if true, only transport n (Z=0,N=1) and p (Z=1,N=0)
  Double_t      fVx, fVy, fVz;

  CshineImqmdGenerator(const CshineImqmdGenerator&);
  CshineImqmdGenerator& operator=(const CshineImqmdGenerator&);

  ClassDef(CshineImqmdGenerator, 1)
};

#endif
