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

  void SetInputFile(const char* fileName);
  void SetOnlyNucleons(Bool_t flag = kTRUE) { fOnlyNucleons = flag; }
  void SetVertex(Double_t vx, Double_t vy, Double_t vz) { fVx = vx; fVy = vy; fVz = vz; }
  void SetVertexSmear(Double_t sx, Double_t sy, Double_t sz) { fSigmaX = sx; fSigmaY = sy; fSigmaZ = sz; }
  void SetBetaCM(Double_t betaZ) { fBetaCM = betaZ; }
  void SetBeamEnergyMeVPerU(Double_t eBeamMeVu, Double_t projA = 124., Double_t targA = 124.);
  void SetRandomPhi(Bool_t flag = kTRUE) { fRandomPhi = flag; }
  Int_t RegisterIons();

  virtual Bool_t Init();
  virtual Bool_t ReadEvent(FairPrimaryGenerator* primGen);

 private:
  TString       fFileName;
  std::ifstream fInputFile; //!
  Bool_t        fOnlyNucleons; // if true, only transport n (Z=0,N=1) and p (Z=1,N=0)
  Bool_t        fRandomPhi;    // random azimuthal event-plane rotation per event
  Bool_t        fIonsRegistered; //!
  Double_t      fVx, fVy, fVz;
  Double_t      fSigmaX, fSigmaY, fSigmaZ;
  Double_t      fBetaCM;       // CM -> Lab boost velocity along +Z (0 = input already in Lab)

  CshineImqmdGenerator(const CshineImqmdGenerator&);
  CshineImqmdGenerator& operator=(const CshineImqmdGenerator&);

  ClassDef(CshineImqmdGenerator, 2)
};

#endif
