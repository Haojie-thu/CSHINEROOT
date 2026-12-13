#include "CshineT0Multi.h"
#include "CshineT0MultiPoint.h"
#include "CshineDetectorList.h"
#include "CshineStack.h"

#include "FairRootManager.h"
#include "FairVolume.h"
#include "FairLogger.h"

#include "TClonesArray.h"
#include "TVirtualMC.h"
#include "TString.h"

CshineT0Multi::CshineT0Multi()
  : FairDetector("CshineT0Multi", kTRUE, kCshineT0Multi),
    fTrackID(-1), fTime(-1.), fLength(-1.), fELoss(0.),
    fPointCollection(new TClonesArray("CshineT0MultiPoint")) {}

CshineT0Multi::CshineT0Multi(const char* name, Bool_t active)
  : FairDetector(name, active, kCshineT0Multi),
    fTrackID(-1), fTime(-1.), fLength(-1.), fELoss(0.),
    fPointCollection(new TClonesArray("CshineT0MultiPoint")) {}

CshineT0Multi::~CshineT0Multi() {
  if (fPointCollection) {
    fPointCollection->Delete();
    delete fPointCollection;
  }
}

void CshineT0Multi::Initialize() {
  FairDetector::Initialize();
}

Bool_t CshineT0Multi::CheckIfSensitive(std::string name) {
  return (name.find("T0Crystal") != std::string::npos ||
          name.find("MultiScint") != std::string::npos);
}

Bool_t CshineT0Multi::ProcessHits(FairVolume* /*vol*/) {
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
    TString vname = gMC->CurrentVolName();
    Int_t subType = vname.Contains("T0Crystal") ? 0 : 1;
    Int_t unitID  = 0;
    if (subType == 0) {
      gMC->CurrentVolID(unitID);
    } else {
      gMC->CurrentVolOffID(1, unitID);
    }
    Int_t detID = subType * 100 + unitID;
    Int_t pdg   = gMC->TrackPid();

    TClonesArray& clref = *fPointCollection;
    Int_t size = clref.GetEntriesFast();
    new (clref[size]) CshineT0MultiPoint(fTrackID, detID, subType, unitID, pdg,
                                         TVector3(fPos.X(), fPos.Y(), fPos.Z()),
                                         TVector3(fMom.Px(), fMom.Py(), fMom.Pz()),
                                         fTime, fLength, fELoss);

    CshineStack* stack = static_cast<CshineStack*>(gMC->GetStack());
    stack->AddPoint(kCshineT0Multi);
  }
  return kTRUE;
}

void CshineT0Multi::Register() {
  FairRootManager::Instance()->Register("CshineT0MultiPoint", "CshineT0Multi", fPointCollection, kTRUE);
}

TClonesArray* CshineT0Multi::GetCollection(Int_t iColl) const {
  return (iColl == 0) ? fPointCollection : nullptr;
}

void CshineT0Multi::Reset() {
  fPointCollection->Clear("C");
}

void CshineT0Multi::ConstructGeometry() {
  TString fileName = GetGeometryFileName();
  if (fileName.EndsWith(".root")) {
    LOG(INFO) << "Constructing CshineT0Multi geometry from ROOT file " << fileName.Data() << FairLogger::endl;
    ConstructRootGeometry();
  } else {
    LOG(FATAL) << "CshineT0Multi only supports .root TGeo geometry files: " << fileName.Data() << FairLogger::endl;
  }
}

ClassImp(CshineT0Multi)
