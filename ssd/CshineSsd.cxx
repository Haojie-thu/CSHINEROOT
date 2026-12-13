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
    fLocalXSum(0.), fLocalYSum(0.),
    fPointCollection(new TClonesArray("CshineSsdPoint")) {}

CshineSsd::CshineSsd(const char* name, Bool_t active)
  : FairDetector(name, active, kCshineSsd),
    fTrackID(-1), fVolumeID(-1), fTime(-1.), fLength(-1.), fELoss(0.),
    fLocalXSum(0.), fLocalYSum(0.),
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
  if (gMC->IsTrackEntering() || gMC->IsNewTrack()) {
    fELoss     = 0.;
    fLocalXSum = 0.;
    fLocalYSum = 0.;
    fTime      = gMC->TrackTime();
    fLength    = gMC->TrackLength();
    gMC->TrackPosition(fPos);
    gMC->TrackMomentum(fMom);
  }

  Double_t edep = gMC->Edep();
  fELoss += edep;
  if (edep > 0. && gGeoManager) {
    TLorentzVector curPos;
    gMC->TrackPosition(curPos);
    Double_t master[3] = {curPos.X(), curPos.Y(), curPos.Z()};
    Double_t local[3]  = {0., 0., 0.};
    gGeoManager->MasterToLocal(master, local);
    fLocalXSum += edep * local[0];
    fLocalYSum += edep * local[1];
  }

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
      Double_t lx = fLocalXSum / fELoss;
      Double_t ly = fLocalYSum / fELoss;
      stripF = static_cast<Int_t>((lx + 3.2) / 0.4);
      if (stripF < 0) stripF = 0;
      if (stripF > 15) stripF = 15;
      subID = stripF;
      if (layerID == 2) {
        stripB = static_cast<Int_t>((ly + 3.2) / 0.4);
        if (stripB < 0) stripB = 0;
        if (stripB > 15) stripB = 15;
      }
    } else if (vname.Contains("SsdCsI")) {
      layerID = 3;
      Int_t csiCopy = 0;
      gMC->CurrentVolID(csiCopy);
      subID = csiCopy;
    }

    // Use 100-stride per layer so 16 strips (0..15) never collide with the next layerID
    Int_t detID = telID * 1000 + layerID * 100 + (subID >= 0 ? subID : 0);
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
  fPointCollection->Clear("C");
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
