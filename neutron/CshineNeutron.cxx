#include "CshineNeutron.h"
#include "CshineNeutronPoint.h"
#include "CshineDetectorList.h"
#include "CshineStack.h"

#include "FairRootManager.h"
#include "FairVolume.h"
#include "FairLogger.h"

#include "TClonesArray.h"
#include "TVirtualMC.h"
#include "TString.h"
#include "TMath.h"

CshineNeutron::CshineNeutron()
  : FairDetector("CshineNeutron", kTRUE, kCshineNeutron),
    fTrackID(-1), fTime(-1.), fLength(-1.), fELoss(0.), fStepLen(0.),
    fLightYieldMeVee(0.), fBirksConst(0.012233),
    fPointCollection(new TClonesArray("CshineNeutronPoint")) {}

CshineNeutron::CshineNeutron(const char* name, Bool_t active)
  : FairDetector(name, active, kCshineNeutron),
    fTrackID(-1), fTime(-1.), fLength(-1.), fELoss(0.), fStepLen(0.),
    fLightYieldMeVee(0.), fBirksConst(0.012233),
    fPointCollection(new TClonesArray("CshineNeutronPoint")) {}

CshineNeutron::~CshineNeutron() {
  if (fPointCollection) {
    fPointCollection->Delete();
    delete fPointCollection;
  }
}

void CshineNeutron::Initialize() {
  FairDetector::Initialize();
}

Bool_t CshineNeutron::CheckIfSensitive(std::string name) {
  return (name.find("NeutronScint") != std::string::npos);
}

Bool_t CshineNeutron::ProcessHits(FairVolume* /*vol*/) {
  if (gMC->IsTrackEntering() || gMC->IsNewTrack()) {
    fELoss           = 0.;
    fStepLen         = 0.;
    fLightYieldMeVee = 0.;
    fTime            = gMC->TrackTime();
    fLength          = gMC->TrackLength();
    gMC->TrackPosition(fPos);
    gMC->TrackMomentum(fMom);
  }

  Double_t edepGeV = gMC->Edep();
  Double_t stepCm  = gMC->TrackStep();
  fELoss   += edepGeV;
  fStepLen += stepCm;

  if (edepGeV > 0.) {
    Double_t edepMeV = edepGeV * 1000.0;
    Int_t pdg = gMC->TrackPid();
    Double_t charge = gMC->TrackCharge();
    if (TMath::Abs(pdg) == 11 || pdg == 22) {
      // Electrons/positrons (and sub-cut photon photo-electron edep) define the MeVee scale
      fLightYieldMeVee += edepMeV;
    } else if (TMath::Abs(charge) < 1e-6) {
      // Neutral hadron local edep comes from sub-cut heavy nuclear recoils (strongly Birks-quenched)
      fLightYieldMeVee += edepMeV / (1.0 + fBirksConst * 1000.0);
    } else if (stepCm > 1e-7) {
      Double_t dEdx = edepMeV / stepCm; // MeV/cm
      fLightYieldMeVee += edepMeV / (1.0 + fBirksConst * dEdx);
    } else {
      fLightYieldMeVee += edepMeV / (1.0 + fBirksConst * 100.0);
    }
  }

  if (gMC->IsTrackExiting() || gMC->IsTrackStop() || gMC->IsTrackDisappeared()) {
    if (fELoss <= 0.) return kFALSE;

    fTrackID = gMC->GetStack()->GetCurrentTrackNumber();
    Int_t unitID = 0;
    gMC->CurrentVolOffID(1, unitID);
    Int_t wallID = unitID / 20;
    Int_t pdg    = gMC->TrackPid();
    Double_t chg = gMC->TrackCharge();

    TClonesArray& clref = *fPointCollection;
    Int_t size = clref.GetEntriesFast();
    new (clref[size]) CshineNeutronPoint(fTrackID, unitID, wallID, unitID, pdg, chg,
                                         fStepLen, fLightYieldMeVee,
                                         TVector3(fPos.X(), fPos.Y(), fPos.Z()),
                                         TVector3(fMom.Px(), fMom.Py(), fMom.Pz()),
                                         fTime, fLength, fELoss);

    CshineStack* stack = static_cast<CshineStack*>(gMC->GetStack());
    stack->AddPoint(kCshineNeutron);
  }
  return kTRUE;
}

void CshineNeutron::Register() {
  FairRootManager::Instance()->Register("CshineNeutronPoint", "CshineNeutron", fPointCollection, kTRUE);
}

TClonesArray* CshineNeutron::GetCollection(Int_t iColl) const {
  return (iColl == 0) ? fPointCollection : nullptr;
}

void CshineNeutron::Reset() {
  fPointCollection->Clear("C");
}

void CshineNeutron::ConstructGeometry() {
  TString fileName = GetGeometryFileName();
  if (fileName.EndsWith(".root")) {
    LOG(INFO) << "Constructing CshineNeutron geometry from ROOT file " << fileName.Data() << FairLogger::endl;
    ConstructRootGeometry();
  } else {
    LOG(FATAL) << "CshineNeutron only supports .root TGeo geometry files: " << fileName.Data() << FairLogger::endl;
  }
}

ClassImp(CshineNeutron)
