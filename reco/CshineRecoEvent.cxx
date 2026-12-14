#include "CshineRecoEvent.h"

CshineRecoTrack::CshineRecoTrack()
  : FairMultiLinkedData_Interface(), fTelID(-1), fStripL1(-1), fStripL2F(-1), fStripL2B(-1),
    fCsiID(-1), fEL1MeV(0.), fEL2MeV(0.), fECsiMeV(0.), fTimeNs(-9999.),
    fThetaDeg(-999.), fPhiDeg(-999.) {}

CshineRecoTrack::CshineRecoTrack(Int_t telID, Int_t stripL1, Int_t stripL2F, Int_t stripL2B,
                                 Int_t csiID, Double_t eL1MeV, Double_t eL2MeV,
                                 Double_t eCsiMeV, Double_t timeNs,
                                 Double_t thetaDeg, Double_t phiDeg)
  : FairMultiLinkedData_Interface(), fTelID(telID), fStripL1(stripL1), fStripL2F(stripL2F),
    fStripL2B(stripL2B), fCsiID(csiID), fEL1MeV(eL1MeV), fEL2MeV(eL2MeV),
    fECsiMeV(eCsiMeV), fTimeNs(timeNs), fThetaDeg(thetaDeg), fPhiDeg(phiDeg) {}

CshineRecoTrack::~CshineRecoTrack() {}

CshineRecoNeutron::CshineRecoNeutron()
  : FairMultiLinkedData_Interface(), fWallID(-1), fUnitID(-1), fLightMeVee(0.), fTofNs(-9999.),
    fBeta(0.), fEnergyMeV(0.), fCrosstalk(kFALSE), fIsGamma(kFALSE) {}

CshineRecoNeutron::CshineRecoNeutron(Int_t wallID, Int_t unitID, Double_t lightMeVee,
                                     Double_t tofNs, Double_t beta, Double_t energyMeV,
                                     Bool_t crosstalk, Bool_t isGamma)
  : FairMultiLinkedData_Interface(), fWallID(wallID), fUnitID(unitID), fLightMeVee(lightMeVee),
    fTofNs(tofNs), fBeta(beta), fEnergyMeV(energyMeV), fCrosstalk(crosstalk), fIsGamma(isGamma) {}

CshineRecoNeutron::~CshineRecoNeutron() {}

CshineRecoGamma::CshineRecoGamma()
  : FairMultiLinkedData_Interface(), fSeedCrystalID(-1), fClusterSize(0), fEnergyMeV(0.),
    fTimeNs(-9999.), fVetoed(kFALSE) {}

CshineRecoGamma::CshineRecoGamma(Int_t seedCrystalID, Int_t clusterSize,
                                 Double_t energyMeV, Double_t timeNs, Bool_t vetoed)
  : FairMultiLinkedData_Interface(), fSeedCrystalID(seedCrystalID), fClusterSize(clusterSize),
    fEnergyMeV(energyMeV), fTimeNs(timeNs), fVetoed(vetoed) {}

CshineRecoGamma::~CshineRecoGamma() {}

CshineEventSummary::CshineEventSummary()
  : TObject(), fMultSsd(0), fMultNeutron(0), fMultGamma(0), fMultT0(0), fMultMulti(0),
    fT0TimeNs(-9999.), fTrueB(-1.) {}

CshineEventSummary::CshineEventSummary(Int_t multSsd, Int_t multNeutron, Int_t multGamma,
                                       Int_t multT0, Int_t multMulti, Double_t t0TimeNs,
                                       Double_t trueB)
  : TObject(), fMultSsd(multSsd), fMultNeutron(multNeutron), fMultGamma(multGamma),
    fMultT0(multT0), fMultMulti(multMulti), fT0TimeNs(t0TimeNs), fTrueB(trueB) {}

CshineEventSummary::~CshineEventSummary() {}

ClassImp(CshineRecoTrack)
ClassImp(CshineRecoNeutron)
ClassImp(CshineRecoGamma)
ClassImp(CshineEventSummary)
