// Unified versioned geometry builder for CSHINE (v2024, v2027) and CSHINE+ (v2030_plus).
//
// Usage:
//   root -l -b -q 'geometry/create_cshine_geo.C("v2030_plus")'  // 12 SSDT, 16 CsI + 3 Veto, 60 NA (15+10+10cm), 4 T0 + 4 Multi
//   root -l -b -q 'geometry/create_cshine_geo.C("v2027")'       // 12 SSDT, 16 CsI + 3 Veto, 40 NA (15+10cm), 4 T0 + 4 Multi
//   root -l -b -q 'geometry/create_cshine_geo.C("v2024")'       //  8 SSDT, 15 CsI + 3 Veto, 20 NA (15cm), 4 T0 + 4 Multi
//
// Coordinate convention:
//   Target at (0, 0, 0), Beam along +Z, +Y vertically upward, right-handed (+X = +Y x +Z).
//   All lengths in cm (ROOT TGeo / FairRoot standard).

#include "TGeoManager.h"
#include "TGeoVolume.h"
#include "TGeoMedium.h"
#include "TGeoMaterial.h"
#include "TGeoMatrix.h"
#include "TMath.h"
#include "TFile.h"
#include "TVector3.h"
#include "TSystem.h"
#include "TString.h"
#include <vector>
#include <map>
#include <iostream>

struct CshineGeoConfig {
  TString tag;
  TString filePrefix;
  std::vector<Double_t> ssdAzDeg;
  std::vector<Double_t> ssdElDeg;
  Double_t ssdRadiusCm;
  Int_t gammaRows;
  Int_t gammaCols;
  Bool_t gammaSkipCorner; // true=omit top-left corner (r=0,c=0 -> 15 CsI crystals as in 2024/2027), false=full 4x4 (16)
  Bool_t gammaAddVeto;    // true=add 3 PVT plastic-scintillator anti-coincidence paddles (top + left + right)
  Double_t gammaAzDeg;
  Double_t gammaRadiusCm;
  Double_t gammaYCm;
  std::vector<Double_t> neutronWallAzDeg;
  std::vector<Double_t> neutronWallDepthCm; // per-wall depth [cm]: 15.0 (2024 batch), 10.0 (new CSHINE+ batch)
  Double_t neutronRadiusCm;
};

static CshineGeoConfig MakeGeoConfig(const TString& tag, const TString& prefixOverride = "") {
  CshineGeoConfig cfg;
  cfg.tag = tag;
  cfg.ssdElDeg = {-13., 18.};
  cfg.ssdRadiusCm = 35.5;
  cfg.gammaRows = 4;
  cfg.gammaCols = 4;
  cfg.gammaAddVeto = kTRUE;
  cfg.gammaAzDeg = 108.0;
  cfg.gammaRadiusCm = 106.0;
  cfg.gammaYCm = -16.5;
  cfg.neutronRadiusCm = 114.0;

  if (tag == "v2024") {
    cfg.filePrefix       = prefixOverride.IsNull() ? "cshine_v2024" : prefixOverride;
    cfg.ssdAzDeg         = {34., 58., -34., -58.}; // 8 SSDTs
    cfg.gammaSkipCorner  = kTRUE;  // 15 CsI(Tl) crystals (7x7x25 cm3, 4x4 minus corner) + 3 veto paddles
    cfg.neutronWallAzDeg   = {-38.0}; // 20 neutron units
    cfg.neutronWallDepthCm = {15.0};  // 15x15x15 cm3 (Dawei Si, NIMA 1070, 170055)
  } else if (tag == "v2027") {
    cfg.filePrefix         = prefixOverride.IsNull() ? "cshine_v2027" : prefixOverride;
    cfg.ssdAzDeg           = {34., 58., 82., -34., -58., -82.}; // 12 SSDTs
    cfg.gammaSkipCorner    = kFALSE; // Full 4x4 = 16 CsI(Tl) crystals (7x7x25 cm3) + 3 veto paddles
    cfg.neutronWallAzDeg   = {38.0, -38.0}; // 40 neutron units
    cfg.neutronWallDepthCm = {15.0, 10.0};  // Wall 0: 15x15x15 cm3 (2024), Wall 1: 15x15x10 cm3 (new)
  } else {
    cfg.tag                = "v2030_plus";
    cfg.filePrefix         = prefixOverride.IsNull() ? "cshine_v2030_plus" : prefixOverride;
    cfg.ssdAzDeg           = {34., 58., 82., -34., -58., -82.}; // 12 SSDTs
    cfg.gammaSkipCorner    = kFALSE; // Full 4x4 = 16 CsI(Tl) crystals (7x7x25 cm3) + 3 veto paddles
    cfg.neutronWallAzDeg   = {38.0, -38.0, -96.0}; // 60 neutron units
    cfg.neutronWallDepthCm = {15.0, 10.0, 10.0};   // Wall 0: 15x15x15 cm3 (2024), Walls 1-2: 15x15x10 cm3 (new)
  }
  return cfg;
}

static TGeoCombiTrans* MakeRadialTransform(Double_t x, Double_t y, Double_t z, const char* name) {
  TVector3 w(x, y, z);
  w = w.Unit();
  TVector3 up(0., 1., 0.);
  TVector3 u = up.Cross(w);
  if (u.Mag() < 1e-6) u.SetXYZ(1., 0., 0.);
  else u = u.Unit();
  TVector3 v = w.Cross(u);
  v = v.Unit();

  Double_t rotMatrix[9] = {
    u.X(), v.X(), w.X(),
    u.Y(), v.Y(), w.Y(),
    u.Z(), v.Z(), w.Z()
  };
  TGeoRotation* rot = new TGeoRotation(name);
  rot->SetMatrix(rotMatrix);
  return new TGeoCombiTrans(x, y, z, rot);
}

static void BuildCshineMaterials(TGeoMedium*& medAir, TGeoMedium*& medVac, TGeoMedium*& medSi,
                                 TGeoMedium*& medCsI, TGeoMedium*& medLYSO, TGeoMedium*& medScint,
                                 TGeoMedium*& medAl, TGeoMedium*& medGlass, TGeoMedium*& medBaF2,
                                 TGeoMedium*& medSn) {
  TGeoElement* elH  = new TGeoElement("H",  "Hydrogen",   1,   1.008);
  TGeoElement* elC  = new TGeoElement("C",  "Carbon",     6,  12.011);
  TGeoElement* elN  = new TGeoElement("N",  "Nitrogen",   7,  14.007);
  TGeoElement* elO  = new TGeoElement("O",  "Oxygen",     8,  15.999);
  TGeoElement* elF  = new TGeoElement("F",  "Fluorine",   9,  18.998);
  TGeoElement* elAl = new TGeoElement("Al", "Aluminum",  13,  26.982);
  TGeoElement* elSi = new TGeoElement("Si", "Silicon",   14,  28.086);
  TGeoElement* elY  = new TGeoElement("Y",  "Yttrium",   39,  88.906);
  TGeoElement* elSn = new TGeoElement("Sn", "Tin124",    50, 123.905);
  TGeoElement* elI  = new TGeoElement("I",  "Iodine",    53, 126.904);
  TGeoElement* elCs = new TGeoElement("Cs", "Cesium",    55, 132.905);
  TGeoElement* elBa = new TGeoElement("Ba", "Barium",    56, 137.327);
  TGeoElement* elLu = new TGeoElement("Lu", "Lutetium",  71, 174.967);
  TGeoElement* elB  = new TGeoElement("B",  "Boron",      5,  10.811);
  TGeoElement* elNa = new TGeoElement("Na", "Sodium",    11,  22.990);

  TGeoMixture* matAir = new TGeoMixture("CshineAir", 2, 0.001205);
  matAir->AddElement(elN, 0.78);
  matAir->AddElement(elO, 0.22);
  medAir = new TGeoMedium("CshineAir", 1, matAir);

  TGeoMixture* matVac = new TGeoMixture("CshineVac", 2, 1.e-16);
  matVac->AddElement(elN, 0.78);
  matVac->AddElement(elO, 0.22);
  medVac = new TGeoMedium("CshineVac", 2, matVac);

  TGeoMaterial* matSi = new TGeoMaterial("CshineSi", 28.086, 14, 2.33);
  medSi = new TGeoMedium("CshineSi", 3, matSi);

  TGeoMixture* matCsI = new TGeoMixture("CshineCsI", 2, 4.51);
  matCsI->AddElement(elCs, 1);
  matCsI->AddElement(elI,  1);
  medCsI = new TGeoMedium("CshineCsI", 4, matCsI);

  TGeoMixture* matLYSO = new TGeoMixture("CshineLYSO", 4, 7.10);
  matLYSO->AddElement(elLu, 0.7145);
  matLYSO->AddElement(elY,  0.0403);
  matLYSO->AddElement(elSi, 0.0637);
  matLYSO->AddElement(elO,  0.1815);
  medLYSO = new TGeoMedium("CshineLYSO", 5, matLYSO);

  // EJ-200 / BC-408 PVT plastic scintillator (C9H10, H:C = 1.111, rho = 1.023 g/cm3)
  TGeoMixture* matScint = new TGeoMixture("CshinePlasticScint", 2, 1.023);
  matScint->AddElement(elC, 9);
  matScint->AddElement(elH, 10);
  medScint = new TGeoMedium("CshinePlasticScint", 6, matScint);

  TGeoMaterial* matAl = new TGeoMaterial("CshineAl", 26.982, 13, 2.70);
  medAl = new TGeoMedium("CshineAl", 7, matAl);

  TGeoMixture* matGlass = new TGeoMixture("CshinePyrex", 5, 2.23);
  matGlass->AddElement(elB,  0.040);
  matGlass->AddElement(elO,  0.540);
  matGlass->AddElement(elNa, 0.028);
  matGlass->AddElement(elAl, 0.012);
  matGlass->AddElement(elSi, 0.380);
  medGlass = new TGeoMedium("CshinePyrex", 8, matGlass);

  TGeoMixture* matBaF2 = new TGeoMixture("CshineBaF2", 2, 4.89);
  matBaF2->AddElement(elBa, 1);
  matBaF2->AddElement(elF,  2);
  medBaF2 = new TGeoMedium("CshineBaF2", 9, matBaF2);

  TGeoMaterial* matSn = new TGeoMaterial("CshineSn124", elSn->A(), elSn->Z(), 7.31);
  medSn = new TGeoMedium("CshineSn124", 10, matSn);
}

static void BuildSsdGeo(const CshineGeoConfig& cfg, const char* outFile) {
  TGeoManager* geo = new TGeoManager("CshineSsdGeo", Form("CSHINE %s SSDT Geometry", cfg.tag.Data()));
  TGeoMedium *medAir, *medVac, *medSi, *medCsI, *medLYSO, *medScint, *medAl, *medGlass, *medBaF2, *medSn;
  BuildCshineMaterials(medAir, medVac, medSi, medCsI, medLYSO, medScint, medAl, medGlass, medBaF2, medSn);

  TGeoVolume* top = geo->MakeBox("TOP", medVac, 500., 500., 500.);
  geo->SetTopVolume(top);

  TGeoVolume* ssdTop = new TGeoVolumeAssembly("CshineSsdTop");
  TGeoVolume* telVol = new TGeoVolumeAssembly("SsdTelescope");

  TGeoVolume* l1Vol = geo->MakeBox("SsdL1Si", medSi, 3.2, 3.2, 0.015);
  l1Vol->SetLineColor(kPink + 1);
  telVol->AddNode(l1Vol, 0, new TGeoTranslation(0., 0., -5.0));

  TGeoVolume* l2Vol = geo->MakeBox("SsdL2Si", medSi, 3.2, 3.2, 0.050);
  l2Vol->SetLineColor(kMagenta - 4);
  telVol->AddNode(l2Vol, 0, new TGeoTranslation(0., 0., -3.8));

  TGeoVolume* csiVol = geo->MakeBox("SsdCsI", medCsI, 1.075, 1.075, 2.5);
  csiVol->SetLineColor(kCyan + 1);
  const Double_t csiPitch = 2.20;
  for (Int_t r = 0; r < 3; ++r) {
    for (Int_t c = 0; c < 3; ++c) {
      telVol->AddNode(csiVol, r * 3 + c, new TGeoTranslation((c - 1) * csiPitch, (1 - r) * csiPitch, 0.0));
    }
  }

  // Hollow Al vacuum target chamber shell (cave.geo is vacuum)
  TGeoVolume* chamberShell = new TGeoVolumeAssembly("TargetChamberAl");
  TGeoVolume* chamberWall  = geo->MakeTube("TargetChamberWall",   medAl, 54.5, 55.0, 29.5);
  TGeoVolume* chamberCap   = geo->MakeTube("TargetChamberEndCap", medAl,  0.0, 55.0,  0.25);
  chamberWall->SetLineColor(kGray + 1); chamberWall->SetTransparency(82);
  chamberCap->SetLineColor(kGray + 1);  chamberCap->SetTransparency(82);
  chamberShell->AddNode(chamberWall, 0);
  chamberShell->AddNode(chamberCap,  0, new TGeoTranslation(0., 0.,  29.75));
  chamberShell->AddNode(chamberCap,  1, new TGeoTranslation(0., 0., -29.75));
  TGeoRotation* chamberRot = new TGeoRotation("chamber_rot");
  chamberRot->RotateX(90.0);
  ssdTop->AddNode(chamberShell, 0, chamberRot);

  // Thin 124Sn target foil (2 mg/cm2 => 2.74 um total thickness, half-z = 1.37e-4 cm, R = 1.5 cm)
  TGeoVolume* targetFoil = geo->MakeTube("TargetFoilSn124", medSn, 0.0, 1.5, 1.37e-4);
  targetFoil->SetLineColor(kRed + 1);
  ssdTop->AddNode(targetFoil, 0);

  Int_t telId = 0;
  for (Double_t azDeg : cfg.ssdAzDeg) {
    for (Double_t elDeg : cfg.ssdElDeg) {
      Double_t az = azDeg * TMath::DegToRad();
      Double_t el = elDeg * TMath::DegToRad();
      Double_t x = cfg.ssdRadiusCm * TMath::Cos(el) * TMath::Sin(az);
      Double_t y = cfg.ssdRadiusCm * TMath::Sin(el);
      Double_t z = cfg.ssdRadiusCm * TMath::Cos(el) * TMath::Cos(az);
      ssdTop->AddNode(telVol, telId, MakeRadialTransform(x, y, z, Form("ssd_rot_%d", telId)));
      ++telId;
    }
  }

  top->AddNode(ssdTop, 0);
  geo->CloseGeometry();
  geo->CheckOverlaps(0.001);
  geo->PrintOverlaps();
  TFile* f = TFile::Open(outFile, "RECREATE");
  top->Write();
  f->Close();
  delete geo;
  std::cout << "[OK] Wrote " << outFile << " (" << telId << " SSDT modules, " << cfg.tag << ")" << std::endl;
}

static void BuildGammaGeo(const CshineGeoConfig& cfg, const char* outFile) {
  TGeoManager* geo = new TGeoManager("CshineGammaGeo", Form("CSHINE %s Gamma Geometry", cfg.tag.Data()));
  TGeoMedium *medAir, *medVac, *medSi, *medCsI, *medLYSO, *medScint, *medAl, *medGlass, *medBaF2, *medSn;
  BuildCshineMaterials(medAir, medVac, medSi, medCsI, medLYSO, medScint, medAl, medGlass, medBaF2, medSn);

  TGeoVolume* top = geo->MakeBox("TOP", medAir, 500., 500., 500.);
  geo->SetTopVolume(top);

  TGeoVolume* gammaTop = new TGeoVolumeAssembly("CshineGammaTop");
  TGeoVolume* emcAssembly = new TGeoVolumeAssembly("GammaEmcAssembly");

  // High-energy Gamma EMC: CsI(Tl) 7.0 x 7.0 x 25.0 cm3 crystals (1 mm inter-crystal gap, pitch 7.1 cm)
  // Specs from CSHINE 2024 gammaSim-veto (Junhuai Xu / Yuhang Qin).
  const Double_t crysW   = 7.0;
  const Double_t crysL   = 25.0;
  const Double_t crysGap = 0.1;
  const Double_t pitch   = crysW + crysGap; // 7.1 cm
  TGeoVolume* crysVol = geo->MakeBox("GammaCrystal", medCsI, 0.5 * crysW, 0.5 * crysW, 0.5 * crysL);
  crysVol->SetLineColor(kOrange + 1);

  Int_t cid = 0;
  for (Int_t r = 0; r < cfg.gammaRows; ++r) {
    for (Int_t c = 0; c < cfg.gammaCols; ++c) {
      // Omit top-left corner (r=0, c=0; corresponds to copyNo=12 in gammaSim-veto) for 15-crystal eras
      if (cfg.gammaSkipCorner && r == 0 && c == 0) continue;
      Double_t cx = (c - 0.5 * (cfg.gammaCols - 1)) * pitch;
      Double_t cy = (0.5 * (cfg.gammaRows - 1) - r) * pitch;
      emcAssembly->AddNode(crysVol, cid++, new TGeoTranslation(cx, cy, 0.0));
    }
  }

  // Anti-coincidence (veto) plastic-scintillator paddles around top (+Y) and sides (+X, -X); bottom open.
  // PVT plastic scintillator (medScint), 5 cm thick x 25 cm deep, 2 mm clearance from outer crystal faces:
  //   - 15-crystal era (v2024, exact gammaSim-veto): 21 cm sides + 34 cm top
  //   - Full 4x4 eras (v2027, v2030_plus): symmetric 28.3 cm sides + 38.7 cm top
  Int_t nVetos = 0;
  if (cfg.gammaAddVeto) {
    const Double_t arrayHalfW = 0.5 * (cfg.gammaCols * crysW + (cfg.gammaCols - 1) * crysGap); // 14.15 cm
    const Double_t arrayHalfH = 0.5 * (cfg.gammaRows * crysW + (cfg.gammaRows - 1) * crysGap); // 14.15 cm
    const Double_t vetoThick  = 5.0;
    const Double_t vetoDepth  = crysL; // 25.0 cm
    const Double_t vetoGap    = 0.2;   // 2.0 mm clearance
    const Double_t xSide = arrayHalfW + vetoGap + 0.5 * vetoThick; // 16.85 cm
    const Double_t yTop  = arrayHalfH + vetoGap + 0.5 * vetoThick; // 16.85 cm

    if (cfg.gammaSkipCorner) {
      const Double_t vetoSideL = 21.0;
      const Double_t vetoTopL  = 34.0;
      TGeoVolume* vetoSideVol = geo->MakeBox("GammaVetoSide", medScint, 0.5 * vetoThick, 0.5 * vetoSideL, 0.5 * vetoDepth);
      TGeoVolume* vetoTopVol  = geo->MakeBox("GammaVetoTop",  medScint, 0.5 * vetoTopL,  0.5 * vetoThick, 0.5 * vetoDepth);
      vetoSideVol->SetLineColor(kRed + 1);
      vetoTopVol->SetLineColor(kRed + 1);

      emcAssembly->AddNode(vetoSideVol, 0, new TGeoTranslation( xSide, -0.5 * pitch,        0.0));
      emcAssembly->AddNode(vetoTopVol,  1, new TGeoTranslation( 0.5 * pitch, yTop,          0.0));
      emcAssembly->AddNode(vetoSideVol, 2, new TGeoTranslation(-xSide, -0.5 * pitch - 2.55, 0.0));
    } else {
      const Double_t vetoSideL = 2.0 * arrayHalfH;                          // 28.3 cm
      const Double_t vetoTopL  = 2.0 * (arrayHalfW + vetoGap + vetoThick);  // 38.7 cm
      TGeoVolume* vetoSideVol = geo->MakeBox("GammaVetoSide", medScint, 0.5 * vetoThick, 0.5 * vetoSideL, 0.5 * vetoDepth);
      TGeoVolume* vetoTopVol  = geo->MakeBox("GammaVetoTop",  medScint, 0.5 * vetoTopL,  0.5 * vetoThick, 0.5 * vetoDepth);
      vetoSideVol->SetLineColor(kRed + 1);
      vetoTopVol->SetLineColor(kRed + 1);

      emcAssembly->AddNode(vetoSideVol, 0, new TGeoTranslation( xSide, 0.0,  0.0));
      emcAssembly->AddNode(vetoTopVol,  1, new TGeoTranslation( 0.0,   yTop, 0.0));
      emcAssembly->AddNode(vetoSideVol, 2, new TGeoTranslation(-xSide, 0.0,  0.0));
    }
    nVetos = 3;
  }

  Double_t az = cfg.gammaAzDeg * TMath::DegToRad();
  Double_t x = cfg.gammaRadiusCm * TMath::Sin(az);
  Double_t z = cfg.gammaRadiusCm * TMath::Cos(az);
  gammaTop->AddNode(emcAssembly, 0, MakeRadialTransform(x, cfg.gammaYCm, z, "gamma_emc_rot"));

  top->AddNode(gammaTop, 0);
  geo->CloseGeometry();
  geo->CheckOverlaps(0.001);
  geo->PrintOverlaps();
  TFile* f = TFile::Open(outFile, "RECREATE");
  top->Write();
  f->Close();
  delete geo;
  std::cout << "[OK] Wrote " << outFile << " (" << cid << " CsI(Tl) Gamma crystals + "
            << nVetos << " veto paddles, " << cfg.tag << ")" << std::endl;
}

static void BuildNeutronGeo(const CshineGeoConfig& cfg, const char* outFile) {
  TGeoManager* geo = new TGeoManager("CshineNeutronGeo", Form("CSHINE %s Neutron Geometry", cfg.tag.Data()));
  TGeoMedium *medAir, *medVac, *medSi, *medCsI, *medLYSO, *medScint, *medAl, *medGlass, *medBaF2, *medSn;
  BuildCshineMaterials(medAir, medVac, medSi, medCsI, medLYSO, medScint, medAl, medGlass, medBaF2, medSn);

  TGeoVolume* top = geo->MakeBox("TOP", medAir, 500., 500., 500.);
  geo->SetTopVolume(top);

  TGeoVolume* nTop = new TGeoVolumeAssembly("CshineNeutronTop");
  TGeoVolume* pmtVol = geo->MakeTube("NeutronPmt", medGlass, 0.0, 2.55, 0.5);
  pmtVol->SetLineColor(kGray + 1);

  std::map<Int_t, TGeoVolume*> unitByDepthMm;
  const Double_t azStep = 10.5;
  const Double_t rowYs[4] = {-25.5, -8.5, 8.5, 25.5};
  Int_t unitId = 0;
  for (size_t w = 0; w < cfg.neutronWallAzDeg.size(); ++w) {
    Double_t wallAz = cfg.neutronWallAzDeg[w];
    Double_t depthCm = (w < cfg.neutronWallDepthCm.size()) ? cfg.neutronWallDepthCm[w] : 15.0;
    Int_t depthMm = TMath::Nint(depthCm * 10.0);
    TGeoVolume* unitAssembly = nullptr;
    auto it = unitByDepthMm.find(depthMm);
    if (it != unitByDepthMm.end()) {
      unitAssembly = it->second;
    } else {
      Double_t halfZ = 0.5 * depthCm;
      TString sName = Form("NeutronScint_%gcm", depthCm);
      TString uName = Form("NeutronUnit_%gcm", depthCm);
      TGeoVolume* scintVol = geo->MakeBox(sName.Data(), medScint, 7.5, 7.5, halfZ);
      scintVol->SetLineColor(kGreen + 2);
      unitAssembly = new TGeoVolumeAssembly(uName.Data());
      unitAssembly->AddNode(scintVol, 0, new TGeoTranslation(0., 0., 0.));
      unitAssembly->AddNode(pmtVol,   0, new TGeoTranslation(0., 0., halfZ + 0.55));
      unitByDepthMm[depthMm] = unitAssembly;
    }

    for (Int_t col = -2; col <= 2; ++col) {
      Double_t az = (wallAz + col * azStep) * TMath::DegToRad();
      Double_t x = cfg.neutronRadiusCm * TMath::Sin(az);
      Double_t z = cfg.neutronRadiusCm * TMath::Cos(az);
      for (Int_t row = 0; row < 4; ++row) {
        nTop->AddNode(unitAssembly, unitId, MakeRadialTransform(x, rowYs[row], z, Form("n_rot_%d", unitId)));
        ++unitId;
      }
    }
  }

  top->AddNode(nTop, 0);
  geo->CloseGeometry();
  geo->CheckOverlaps(0.001);
  geo->PrintOverlaps();
  TFile* f = TFile::Open(outFile, "RECREATE");
  top->Write();
  f->Close();
  delete geo;
  std::cout << "[OK] Wrote " << outFile << " (" << unitId << " Neutron units, " << cfg.tag << ")" << std::endl;
}

static void BuildT0MultiGeo(const CshineGeoConfig& cfg, const char* outFile) {
  TGeoManager* geo = new TGeoManager("CshineT0MultiGeo", Form("CSHINE %s T0/Multi Geometry", cfg.tag.Data()));
  TGeoMedium *medAir, *medVac, *medSi, *medCsI, *medLYSO, *medScint, *medAl, *medGlass, *medBaF2, *medSn;
  BuildCshineMaterials(medAir, medVac, medSi, medCsI, medLYSO, medScint, medAl, medGlass, medBaF2, medSn);

  TGeoVolume* top = geo->MakeBox("TOP", medVac, 500., 500., 500.);
  geo->SetTopVolume(top);

  TGeoVolume* tmTop = new TGeoVolumeAssembly("CshineT0MultiTop");

  TGeoVolume* t0Vol = geo->MakeTube("T0Crystal", medBaF2, 0.0, 2.0, 2.5);
  t0Vol->SetLineColor(kYellow + 1);
  const Double_t t0AzDeg[2] = {125., -125.};
  const Double_t t0ElDeg[2] = {-22., 22.};
  const Double_t R_T0 = 22.0;
  Int_t t0Id = 0;
  for (Int_t ia = 0; ia < 2; ++ia) {
    for (Int_t ie = 0; ie < 2; ++ie) {
      Double_t az = t0AzDeg[ia] * TMath::DegToRad();
      Double_t el = t0ElDeg[ie] * TMath::DegToRad();
      Double_t x = R_T0 * TMath::Cos(el) * TMath::Sin(az);
      Double_t y = R_T0 * TMath::Sin(el);
      Double_t z = R_T0 * TMath::Cos(el) * TMath::Cos(az);
      tmTop->AddNode(t0Vol, t0Id, MakeRadialTransform(x, y, z, Form("t0_rot_%d", t0Id)));
      ++t0Id;
    }
  }

  TGeoVolume* mScintVol = geo->MakeBox("MultiScint", medScint, 4.6, 4.6, 4.8);
  mScintVol->SetLineColor(kAzure + 7);
  TGeoVolume* mPmtVol = geo->MakeTube("MultiPmt", medGlass, 0.0, 3.2, 3.25);
  mPmtVol->SetLineColor(kCyan + 2);
  TGeoVolume* mUnit = new TGeoVolumeAssembly("MultiUnit");
  mUnit->AddNode(mScintVol, 0, new TGeoTranslation(0., 0.,  0.0));
  mUnit->AddNode(mPmtVol,   0, new TGeoTranslation(0., 0., -8.05));

  const Double_t mPos[4][3] = {
    {-9.6, -5.8, -25.5}, {-9.6, 4.6, -25.5},
    { 9.6, -5.8, -25.5}, { 9.6, 4.6, -25.5}
  };
  for (Int_t i = 0; i < 4; ++i) {
    tmTop->AddNode(mUnit, i, new TGeoTranslation(mPos[i][0], mPos[i][1], mPos[i][2]));
  }

  top->AddNode(tmTop, 0);
  geo->CloseGeometry();
  geo->CheckOverlaps(0.001);
  geo->PrintOverlaps();
  TFile* f = TFile::Open(outFile, "RECREATE");
  top->Write();
  f->Close();
  delete geo;
  std::cout << "[OK] Wrote " << outFile << " (" << t0Id << " T0 + 4 Multiplicity units, " << cfg.tag << ")" << std::endl;
}

void create_cshine_geo(const char* tag = "v2030_plus", const char* prefixOverride = "") {
  TString outDir = gSystem->Getenv("VMCWORKDIR");
  if (outDir.IsNull()) outDir = ".";
  outDir += "/geometry";

  CshineGeoConfig cfg = MakeGeoConfig(tag, prefixOverride);
  BuildSsdGeo(cfg,     Form("%s/%s_ssd.root",     outDir.Data(), cfg.filePrefix.Data()));
  BuildGammaGeo(cfg,   Form("%s/%s_gamma.root",   outDir.Data(), cfg.filePrefix.Data()));
  BuildNeutronGeo(cfg, Form("%s/%s_neutron.root", outDir.Data(), cfg.filePrefix.Data()));
  BuildT0MultiGeo(cfg, Form("%s/%s_t0multi.root", outDir.Data(), cfg.filePrefix.Data()));
}
