#include "CshineGamma.h"
#include "CshineGammaPoint.h"
#include "CshineDetectorList.h"
#include "CshineStack.h"

#include "FairRootManager.h"
#include "FairVolume.h"
#include "FairLogger.h"

#include "TClonesArray.h"
#include "TVirtualMC.h"
#include "TString.h"

CshineGamma::CshineGamma()
  : FairDetector("CshineGamma", kTRUE, kCshineGamma),
    fTrackID(-1), fTime(-1.), fLength(-1.), fELoss(0.),
    fPointCollection(new TClonesArray("CshineGammaPoint")) {}

CshineGamma::CshineGamma(const char* name, Bool_t active)
  : FairDetector(name, active, kCshineGamma),
    fTrackID(-1), fTime(-1.), fLength(-1.), fELoss(0.),
    fPointCollection(new TClonesArray("CshineGammaPoint")) {}

CshineGamma::~CshineGamma() {
  if (fPointCollection) {
    fPointCollection->Delete();
    delete fPointCollection;
  }
}

void CshineGamma::Initialize() {
  FairDetector::Initialize();
}

Bool_t CshineGamma::CheckIfSensitive(std::string name) {
  return (name.find("GammaCrystal") != std::string::npos) ||
         (name.find("GammaVeto")    != std::string::npos);
}

Bool_t CshineGamma::ProcessHits(FairVolume* /*vol*/) {
  if (gMC->IsTrackEntering() || gMC->IsNewTrack()) {
    fELoss  = 0.;
    fTime   = gMC->TrackTime();
    fLength = gMC->TrackLength();
    gMC->TrackPosition(fPos);
    gMC->TrackMomentum(fMom);
  }

  fELoss += gMC->Edep();

  if (gMC->IsTrackExiting() || gMC->IsTrackStop() || gMC->IsTrackDisappeared()) {
    if (fELoss <= 0.) return kFALSE;

    fTrackID = gMC->GetStack()->GetCurrentTrackNumber();
    Int_t volCopyNo = 0;
    gMC->CurrentVolID(volCopyNo);
    const char* volNameC = gMC->CurrentVolName();
    Bool_t isVeto = (volNameC && std::string(volNameC).find("GammaVeto") != std::string::npos);
    Int_t subType = isVeto ? 1 : 0;
    Int_t detID   = isVeto ? (100 + volCopyNo) : volCopyNo;
    Int_t pdg = gMC->TrackPid();

    TClonesArray& clref = *fPointCollection;
    Int_t size = clref.GetEntriesFast();
    new (clref[size]) CshineGammaPoint(fTrackID, detID, volCopyNo, pdg,
                                       TVector3(fPos.X(), fPos.Y(), fPos.Z()),
                                       TVector3(fMom.Px(), fMom.Py(), fMom.Pz()),
                                       fTime, fLength, fELoss, subType);

    CshineStack* stack = static_cast<CshineStack*>(gMC->GetStack());
    stack->AddPoint(kCshineGamma);
  }
  return kTRUE;
}

void CshineGamma::Register() {
  FairRootManager::Instance()->Register("CshineGammaPoint", "CshineGamma", fPointCollection, kTRUE);
}

TClonesArray* CshineGamma::GetCollection(Int_t iColl) const {
  return (iColl == 0) ? fPointCollection : nullptr;
}

void CshineGamma::Reset() {
  fPointCollection->Clear("C");
}

void CshineGamma::ConstructGeometry() {
  TString fileName = GetGeometryFileName();
  if (fileName.EndsWith(".root")) {
    LOG(INFO) << "Constructing CshineGamma geometry from ROOT file " << fileName.Data() << FairLogger::endl;
    ConstructRootGeometry();
  } else {
    LOG(FATAL) << "CshineGamma only supports .root TGeo geometry files: " << fileName.Data() << FairLogger::endl;
  }
}

ClassImp(CshineGamma)
