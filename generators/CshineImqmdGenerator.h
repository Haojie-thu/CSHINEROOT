#ifndef CSHINEIMQMDGENERATOR_H
#define CSHINEIMQMDGENERATOR_H 1

#include "FairGenerator.h"
#include "TString.h"
#include <fstream>
#include <map>
#include <string>

class FairPrimaryGenerator;

// FairGenerator reading ImQMD + GEMINI ASCII event files.
// Supports two explicit formats (logged in Init()):
//   kParticipantLab (default):
//     14-column event header: evtId K1 K2 K3 K4 cm_x..targ_z (boundary by column count)
//      8-column particle row: x y z px py pz tag co_num
//        - x, y, z [fm] ignored for Geant4 injection (macroscopic target vertex used)
//        - px, py, pz [GeV/c] Lab-frame total momentum (no *A, no CM->Lab boost)
//        - tag == 1 (p), tag == -1 (n), tag >= 100 (Z = tag - 100, A = co_num; Z==0 && A>=2 split into A neutrons)
//        - optional <file>.bmap sidecar ("evtId b_fm") auto-loaded for impact parameter
//   kGeminiOutCM (legacy compatibility, e.g. input/sample_imqmd_gemini_4evt.dat):
//     Event header: <nTracks> <b_fm> <evtId> ...
//     Particle row: <Z> <N> <px/A_MeVc> <py/A_MeVc> <pz/A_MeVc> ...
//        - CM-frame momentum per nucleon [MeV/c], multiplied by A for composite fragments
//        - CM -> Lab Lorentz boost applied via SetBeamEnergyMeVPerU() / SetBetaCM()
class CshineImqmdGenerator : public FairGenerator {
 public:
  enum EInputFormat {
    kParticipantLab = 0,
    kGeminiOutCM    = 1
  };

  CshineImqmdGenerator();
  CshineImqmdGenerator(const char* fileName, EInputFormat fmt = kParticipantLab);
  virtual ~CshineImqmdGenerator();

  void SetInputFile(const char* fileName);
  void SetInputFormat(EInputFormat fmt);
  EInputFormat GetInputFormat() const { return fInputFormat; }

  void SetOnlyNucleons(Bool_t flag = kTRUE) { fOnlyNucleons = flag; }
  void SetVertex(Double_t vx, Double_t vy, Double_t vz) { fVx = vx; fVy = vy; fVz = vz; }
  void SetVertexSmear(Double_t sx, Double_t sy, Double_t sz) { fSigmaX = sx; fSigmaY = sy; fSigmaZ = sz; }
  void SetBetaCM(Double_t betaZ) { fBetaCM = betaZ; }
  void SetBeamEnergyMeVPerU(Double_t eBeamMeVu, Double_t projA = 124., Double_t targA = 124.);
  void SetRandomPhi(Bool_t flag = kTRUE) { fRandomPhi = flag; }
  Int_t RegisterIons();

  virtual Bool_t Init() override;
  virtual Bool_t ReadEvent(FairPrimaryGenerator* primGen) override;

 private:
  void LoadBMapSidecar();
  Bool_t ReadEventParticipantLab(FairPrimaryGenerator* primGen);
  Bool_t ReadEventGeminiOutCM(FairPrimaryGenerator* primGen);

  TString       fFileName;
  EInputFormat  fInputFormat;
  std::ifstream fInputFile;            //!
  std::string   fPendingLine;          //!
  Bool_t        fHasPendingLine;       //!
  std::map<Int_t, Double_t> fBMap;     //!
  Bool_t        fOnlyNucleons;         // if true, only transport n and p
  Bool_t        fRandomPhi;            // random azimuthal event-plane rotation per event
  Bool_t        fIonsRegistered;       //!
  Double_t      fVx, fVy, fVz;
  Double_t      fSigmaX, fSigmaY, fSigmaZ;
  Double_t      fBetaCM;               // CM -> Lab boost velocity along +Z (used in kGeminiOutCM)

  CshineImqmdGenerator(const CshineImqmdGenerator&);
  CshineImqmdGenerator& operator=(const CshineImqmdGenerator&);

  ClassDef(CshineImqmdGenerator, 3)
};

#endif
