#include "CshineSsd.h"
#include "CshineSsdPoint.h"
#include "CshineDetectorList.h"
#include "CshineStack.h"

#include "FairRootManager.h"
#include "FairVolume.h"
#include "FairLogger.h"

#include "TClonesArray.h"
#include "TVirtualMC.h"
#include "TGeoManager.h"
#include "TString.h"

CshineSsd::CshineSsd()
  : FairDetector("CshineSsd", kTRUE, kCshineSsd),
    fTrackID(-1), fVolumeID(-1), fTime(-1.), fLength(-1.), fELoss(0.),
    fPointCollection(new TClonesArray("CshineSsdPoint")) {}

CshineSsd::CshineSsd(const char* name, Bool_t active)
  : FairDetector(name, active, kCshineSsd),
    fTrackID(-1), fVolumeID(-1), fTime(-1.), fLength(-1.), fELoss(0.),
    fPointCollection(new TClonesArray("CshineSsdPoint")) {}

CshineSsd::~CshineSsd() {
  if (fPointCollection) {
    fPointCollection->Delete();
    delete fPointCollection;
  }
}

void CshineSsd::Initialize() {
  FairDetector::Initialize();
}

Bool_t CshineSsd::CheckIfSensitive(std::string name) {
  return (name.find("SsdL1Si") != std::string::npos ||
          name.find("SsdL2Si") != std::string::npos ||
          name.find("SsdCsI")  != std::string::npos);
}

Bool_t CshineSsd::ProcessHits(FairVolume* vol) {
  if (gMC->IsTrackEntering()) {
    fELoss  = 0.;
    fTime   = gMC->TrackTime();
    fLength = gMC->TrackLength();
    gMC->TrackPosition(fPos);
    gMC->TrackMomentum(fMom);
  }

  fELoss += gMC->Edep();

  if (gMC->IsTrackExiting() || gMC->IsTrackStop() || gMC->IsTrackDisappeared()) {
    if (fELoss <= 0.) return kFALSE;

    fTrackID  = gMC->GetStack()->GetCurrentTrackNumber();
    fVolumeID = vol->getMCid();
    Int_t pdg = gMC->TrackPid();

    Int_t telID = 0;
    gMC->CurrentVolOffID(1, telID);
    TString vname = gMC->CurrentVolName();

    Int_t layerID = 0, subID = -1, stripF = -1, stripB = -1;
    if (vname.Contains("SsdL1Si") || vname.Contains("SsdL2Si")) {
      layerID = vname.Contains("SsdL1Si") ? 1 : 2;
      Double_t master[3] = {fPos.X(), fPos.Y(), fPos.Z()};
      Double_t local[3]  = {0., 0., 0.};
      if (gGeoManager) gGeoManager->MasterToLocal(master, local);
      stripF = static_cast<Int_t>((local[0] + 3.2) / 0.4);
      if (stripF < 0) stripF = 0;
      if (stripF > 15) stripF = 15;
      subID = stripF;
      if (layerID == 2) {
        stripB = static_cast<Int_t>((local[1] + 3.2) / 0.4);
        if (stripB < 0) stripB = 0;
        if (stripB > 15) stripB = 15;
      }
    } else if (vname.Contains("SsdCsI")) {
      layerID = 3;
      Int_t csiCopy = 0;
      gMC->CurrentVolID(csiCopy);
      subID = csiCopy;
    }

    Int_t detID = telID * 100 + layerID * 10 + (subID >= 0 ? subID : 0);
    TClonesArray& clref = *fPointCollection;
    Int_t size = clref.GetEntriesFast();
    new (clref[size]) CshineSsdPoint(fTrackID, detID, telID, layerID, subID, stripF, stripB, pdg,
                                     TVector3(fPos.X(), fPos.Y(), fPos.Z()),
                                     TVector3(fMom.Px(), fMom.Py(), fMom.Pz()),
                                     fTime, fLength, fELoss);

    CshineStack* stack = static_cast<CshineStack*>(gMC->GetStack());
    stack->AddPoint(kCshineSsd);
  }
  return kTRUE;
}

void CshineSsd::Register() {
  FairRootManager::Instance()->Register("CshineSsdPoint", "CshineSsd", fPointCollection, kTRUE);
}

TClonesArray* CshineSsd::GetCollection(Int_t iColl) const {
  return (iColl == 0) ? fPointCollection : nullptr;
}

void CshineSsd::Reset() {
  fPointCollection->Clear();
}

void CshineSsd::ConstructGeometry() {
  TString fileName = GetGeometryFileName();
  if (fileName.EndsWith(".root")) {
    LOG(INFO) << "Constructing CshineSsd geometry from ROOT file " << fileName.Data() << FairLogger::endl;
    ConstructRootGeometry();
  } else {
    LOG(FATAL) << "CshineSsd only supports .root TGeo geometry files: " << fileName.Data() << FairLogger::endl;
  }
}

ClassImp(CshineSsd)
