// Unified versioned geometry builder for CSHINE (v2024, v2027) and CSHINE+ (v2030_plus).
//
// Usage:
//   root -l -b -q 'geometry/create_cshine_geo.C("v2024")'       // True 2024 RIBLL1 setup (NIMA 1070 / PRC 113)
//   root -l -b -q 'geometry/create_cshine_geo.C("v2027")'       // 2027 upgrade extrapolated from v2024
//   root -l -b -q 'geometry/create_cshine_geo.C("v2030_plus")'  // CSHINE+ 2030 extrapolated from v2024
//
// Published 2024 experimental baseline (124Sn+124Sn @ 25 MeV/u, RIBLL1):
//   - Dawei Si et al., Nucl. Instrum. Meth. A 1070, 170055 (2025) [Tables 1-2, Sec. 4.1, Fig. 7]
//   - Junhuai Xu et al., Phys. Rev. C 113, 044613 (2026) [Sec. II, Fig. 1]
//   - Junhuai Xu / Yuhang Qin gammaSim-veto (CsI 7x7x25 cm^3 + 3 PVT veto paddles)
//
// Coordinate convention (right-handed FairRoot / ROOT TGeo standard, all lengths in cm):
//   Target at (0, 0, 0), Beam along +Z, +Y vertically upward, +X = +Y x +Z (beam-LEFT), -X = beam-RIGHT.
//   Mapping from NIMA 1070 spherical (R, theta_lab, phi_lab) where phi_lab=90 deg is horizontal beam-RIGHT:
//     x = -R * sin(theta_lab) * sin(phi_lab)
//     y =  R * sin(theta_lab) * cos(phi_lab)
//     z =  R * cos(theta_lab)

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

struct SphericalPos {
  Double_t rCm;
  Double_t thetaLabDeg;
  Double_t phiLabDeg;
};

struct NeutronWallSpec {
  Double_t depthCm; // 15.0 (2024 batch) or 10.0 (new CSHINE+ batch)
  // 20 units stored column-major: index = col * 4 + row (col = 0..4, row = 0..3)
  // so CshineRecoTask 4-neighbor crosstalk indexing (row = local%4, col = local/4) stays exact.
  std::vector<TVector3> unitCentersCm;
};

struct CshineGeoConfig {
  TString tag;
  TString filePrefix;
  Double_t chamberInnerRadiusCm;
  Double_t chamberHalfHeightCm;
  Double_t targetHalfThicknessCm;
  std::vector<SphericalPos> ssdPlacements;
  Int_t gammaRows;
  Int_t gammaCols;
  Bool_t gammaSkipCorner; // true = omit top-left corner (r=0,c=0 -> 15 CsI crystals), false = full 4x4 (16)
  Bool_t gammaAddVeto;    // true = 3 PVT plastic-scintillator anti-coincidence paddles (top + left + right)
  Double_t gammaAzDeg;    // +110 deg (beam-LEFT, i.e., theta_lab = -110 deg in NIMA 1070)
  Double_t gammaRadiusCm; // 115.0 cm
  Double_t gammaYCm;      // 0.0 cm (beam height)
  std::vector<NeutronWallSpec> neutronWalls;
  Bool_t addLsBarrel;     // true in v2024: phi 34.8 x 102 cm liquid scintillator barrel at R=513 cm, theta=80 deg
  std::vector<SphericalPos> t0Placements;
};

static TVector3 SphericalToLab(Double_t rCm, Double_t thetaLabDeg, Double_t phiLabDeg) {
  const Double_t th = thetaLabDeg * TMath::DegToRad();
  const Double_t ph = phiLabDeg   * TMath::DegToRad();
  return TVector3(-rCm * TMath::Sin(th) * TMath::Sin(ph),
                   rCm * TMath::Sin(th) * TMath::Cos(ph),
                   rCm * TMath::Cos(th));
}

// Exact 2024 20-unit neutron array coordinates from Dawei Si et al., NIMA 1070, 170055 (2025), Table 2.
// Returned in column-major order (col=0..4, row=0..3) for CshineRecoTask neighbor indexing.
static std::vector<TVector3> MakeTable2NeutronWall(Bool_t mirrorLeft) {
  // Table 2: [row][col] = {R_cm, theta_lab_deg, phi_lab_deg}
  static const SphericalPos kTbl2[4][5] = {
    { {220.5, 30., 104.}, {220.7, 35., 102.}, {220.7, 41., 101.}, {220.7, 46., 100.}, {220.5, 52.,  99.} },
    { {221.1, 29.,  93.}, {221.4, 34.,  93.}, {221.4, 40.,  92.}, {221.4, 46.,  92.}, {221.2, 51.,  92.} },
    { {221.7, 29.,  81.}, {221.9, 35.,  83.}, {222.0, 40.,  83.}, {221.9, 46.,  84.}, {221.7, 51.,  85.} },
    { {222.1, 30.,  70.}, {222.3, 36.,  73.}, {222.4, 41.,  75.}, {222.3, 46.,  76.}, {222.1, 52.,  77.} }
  };
  std::vector<TVector3> centers;
  centers.reserve(20);
  for (Int_t col = 0; col < 5; ++col) {
    for (Int_t row = 0; row < 4; ++row) {
      const SphericalPos& s = kTbl2[row][col];
      Double_t phi = mirrorLeft ? -s.phiLabDeg : s.phiLabDeg;
      centers.push_back(SphericalToLab(s.rCm, s.thetaLabDeg, phi));
    }
  }
  return centers;
}

// Extrapolated beam-RIGHT wing wall (v2030_plus Wall 2): continues Table 2's 6-deg spherical frame
// from theta = 58..82 deg at matching horizontal radius (219.5 cm) and row heights.
static std::vector<TVector3> MakeWingNeutronWall() {
  static const Double_t kAzDeg[5] = {-58., -64., -70., -76., -82.};
  static const Double_t kRowY[4]  = {-27.1, -5.7, 16.3, 38.4};
  const Double_t rHoriz = 219.5;
  std::vector<TVector3> centers;
  centers.reserve(20);
  for (Int_t col = 0; col < 5; ++col) {
    Double_t az = kAzDeg[col] * TMath::DegToRad();
    Double_t x  = rHoriz * TMath::Sin(az);
    Double_t z  = rHoriz * TMath::Cos(az);
    for (Int_t row = 0; row < 4; ++row) {
      centers.emplace_back(x, kRowY[row], z);
    }
  }
  return centers;
}

static CshineGeoConfig MakeGeoConfig(const TString& tag, const TString& prefixOverride = "") {
  CshineGeoConfig cfg;
  cfg.tag = tag;

  // RIBLL1 Large Scattering Chamber (1.5 m inner diameter) & 1.0 mg/cm^2 124Sn target (NIMA 1070 Sec. 4.1)
  cfg.chamberInnerRadiusCm  = 75.0;
  cfg.chamberHalfHeightCm   = 35.0;
  cfg.targetHalfThicknessCm = 6.84e-5; // 1.0 mg/cm^2 / 7.31 g/cm^3 = 1.368 um -> half-z = 0.684 um

  // Gamma Big Array: 7x7x25 cm^3 CsI(Tl) + 3 PVT veto paddles at R = 115 cm, theta_lab = -110 deg (beam-LEFT)
  cfg.gammaRows     = 4;
  cfg.gammaCols     = 4;
  cfg.gammaAddVeto  = kTRUE;
  cfg.gammaAzDeg    = 110.0;
  cfg.gammaRadiusCm = 115.0;
  cfg.gammaYCm      = 0.0;

  // 4 BaF2 T0 start counters: exact NIMA 1070 Table 1 (R = 18 cm, theta = 145 deg, phi = +/-57, +/-112 deg)
  cfg.t0Placements = {
    {18.0, 145.0,  -57.0},
    {18.0, 145.0, -112.0},
    {18.0, 145.0,   57.0},
    {18.0, 145.0,  112.0}
  };

  // Beam-RIGHT 2x3 SSDT block (SSDT 1-6: 25 < theta_lab < 65 deg, 40 < phi_lab < 120 deg; NIMA 1070 Sec. 4.1)
  const Double_t rSsd = 42.0;
  const std::vector<SphericalPos> ssdRight6 = {
    {rSsd, 30.0,  62.0}, {rSsd, 46.0,  62.0}, {rSsd, 62.0,  62.0}, // SSDT 1-3 (upper row)
    {rSsd, 30.0, 112.0}, {rSsd, 46.0, 112.0}, {rSsd, 62.0, 112.0}  // SSDT 4-6 (lower row)
  };
  // Mirrored beam-LEFT 2x3 SSDT block for 12-SSDT upgrade eras (v2027 / v2030_plus)
  const std::vector<SphericalPos> ssdLeft6 = {
    {rSsd, 30.0,  -62.0}, {rSsd, 46.0,  -62.0}, {rSsd, 62.0,  -62.0},
    {rSsd, 30.0, -112.0}, {rSsd, 46.0, -112.0}, {rSsd, 62.0, -112.0}
  };

  if (tag == "v2024") {
    cfg.filePrefix      = prefixOverride.IsNull() ? "cshine_v2024" : prefixOverride;
    cfg.ssdPlacements   = ssdRight6;
    // SSDT 7 (theta_lab = +90 deg, beam-RIGHT) & SSDT 8 (theta_lab = -70 deg, beam-LEFT)
    // Note: in the 2024 experiment, SSDT 7-8 used an ionization chamber in front of DSSD + 3x3 CsI.
    cfg.ssdPlacements.push_back({rSsd, 90.0,  90.0});
    cfg.ssdPlacements.push_back({rSsd, 70.0, -90.0});
    cfg.gammaSkipCorner = kTRUE; // 15 CsI(Tl) crystals (4x4 minus corner) + asymmetric gammaSim-veto paddles
    cfg.neutronWalls    = { {15.0, MakeTable2NeutronWall(kFALSE)} }; // 20 units (15 cm)
    cfg.addLsBarrel     = kTRUE; // 2024 phi 34.8 x 102 cm liquid scintillator barrel at R=513 cm, theta=80 deg
  } else if (tag == "v2027") {
    cfg.filePrefix      = prefixOverride.IsNull() ? "cshine_v2027" : prefixOverride;
    cfg.ssdPlacements   = ssdRight6;
    cfg.ssdPlacements.insert(cfg.ssdPlacements.end(), ssdLeft6.begin(), ssdLeft6.end()); // 12 SSDTs
    cfg.gammaSkipCorner = kFALSE; // Full 4x4 = 16 CsI(Tl) crystals + symmetric 3-sided veto
    cfg.neutronWalls    = {
      {15.0, MakeTable2NeutronWall(kFALSE)}, // Wall 0: 2024 15 cm batch (beam-RIGHT)
      {10.0, MakeTable2NeutronWall(kTRUE)}   // Wall 1: new 10 cm batch (mirrored beam-LEFT)
    };
    cfg.addLsBarrel     = kFALSE;
  } else {
    cfg.tag             = "v2030_plus";
    cfg.filePrefix      = prefixOverride.IsNull() ? "cshine_v2030_plus" : prefixOverride;
    cfg.ssdPlacements   = ssdRight6;
    cfg.ssdPlacements.insert(cfg.ssdPlacements.end(), ssdLeft6.begin(), ssdLeft6.end()); // 12 SSDTs
    cfg.gammaSkipCorner = kFALSE; // Full 4x4 = 16 CsI(Tl) crystals + symmetric 3-sided veto
    cfg.neutronWalls    = {
      {15.0, MakeTable2NeutronWall(kFALSE)}, // Wall 0: 2024 15 cm batch (beam-RIGHT, 29-52 deg)
      {10.0, MakeTable2NeutronWall(kTRUE)},  // Wall 1: new 10 cm batch (beam-LEFT, 29-52 deg)
      {10.0, MakeWingNeutronWall()}          // Wall 2: new 10 cm wing (beam-RIGHT, 58-82 deg)
    };
    cfg.addLsBarrel     = kFALSE;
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

  // BB7 silicon strip detectors (6.4 x 6.4 cm^2 active area) + 3x3 CsI(Tl) hodoscope (5 cm deep)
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

  // Hollow Al RIBLL1 Large Scattering Chamber (1.5 m inner diameter, 5 mm wall; cave.geo is vacuum)
  const Double_t rIn  = cfg.chamberInnerRadiusCm;
  const Double_t rOut = rIn + 0.5;
  const Double_t hIn  = cfg.chamberHalfHeightCm - 0.5;
  TGeoVolume* chamberShell = new TGeoVolumeAssembly("TargetChamberAl");
  TGeoVolume* chamberWall  = geo->MakeTube("TargetChamberWall",   medAl, rIn, rOut, hIn);
  TGeoVolume* chamberCap   = geo->MakeTube("TargetChamberEndCap", medAl, 0.0, rOut, 0.25);
  chamberWall->SetLineColor(kGray + 1); chamberWall->SetTransparency(82);
  chamberCap->SetLineColor(kGray + 1);  chamberCap->SetTransparency(82);
  chamberShell->AddNode(chamberWall, 0);
  chamberShell->AddNode(chamberCap,  0, new TGeoTranslation(0., 0.,  hIn + 0.25));
  chamberShell->AddNode(chamberCap,  1, new TGeoTranslation(0., 0., -hIn - 0.25));
  TGeoRotation* chamberRot = new TGeoRotation("chamber_rot");
  chamberRot->RotateX(90.0);
  ssdTop->AddNode(chamberShell, 0, chamberRot);

  // Thin 124Sn target foil (1.0 mg/cm^2 => 1.37 um total thickness, R = 1.5 cm)
  TGeoVolume* targetFoil = geo->MakeTube("TargetFoilSn124", medSn, 0.0, 1.5, cfg.targetHalfThicknessCm);
  targetFoil->SetLineColor(kRed + 1);
  ssdTop->AddNode(targetFoil, 0);

  Int_t telId = 0;
  for (const SphericalPos& sp : cfg.ssdPlacements) {
    TVector3 p = SphericalToLab(sp.rCm, sp.thetaLabDeg, sp.phiLabDeg);
    ssdTop->AddNode(telVol, telId, MakeRadialTransform(p.X(), p.Y(), p.Z(), Form("ssd_rot_%d", telId)));
    ++telId;
  }

  top->AddNode(ssdTop, 0);
  geo->CloseGeometry();
  geo->CheckOverlaps(0.001);
  geo->PrintOverlaps();
  TFile* f = TFile::Open(outFile, "RECREATE");
  top->Write();
  f->Close();
  delete geo;
  std::cout << "[OK] Wrote " << outFile << " (" << telId << " SSDT modules, LSC R="
            << cfg.chamberInnerRadiusCm << " cm, " << cfg.tag << ")" << std::endl;
}

static void BuildGammaGeo(const CshineGeoConfig& cfg, const char* outFile) {
  TGeoManager* geo = new TGeoManager("CshineGammaGeo", Form("CSHINE %s Gamma Geometry", cfg.tag.Data()));
  TGeoMedium *medAir, *medVac, *medSi, *medCsI, *medLYSO, *medScint, *medAl, *medGlass, *medBaF2, *medSn;
  BuildCshineMaterials(medAir, medVac, medSi, medCsI, medLYSO, medScint, medAl, medGlass, medBaF2, medSn);

  TGeoVolume* top = geo->MakeBox("TOP", medAir, 500., 500., 500.);
  geo->SetTopVolume(top);

  TGeoVolume* gammaTop = new TGeoVolumeAssembly("CshineGammaTop");
  TGeoVolume* emcAssembly = new TGeoVolumeAssembly("GammaEmcAssembly");

  // High-energy Gamma EMC: CsI(Tl) 7.0 x 7.0 x 25.0 cm^3 crystals (1 mm inter-crystal gap, pitch 7.1 cm)
  // Specs from CSHINE 2024 gammaSim-veto (Junhuai Xu / Yuhang Qin) & PRC 113, 044613 (2026).
  const Double_t crysW   = 7.0;
  const Double_t crysL   = 25.0;
  const Double_t crysGap = 0.1;
  const Double_t pitch   = crysW + crysGap; // 7.1 cm
  TGeoVolume* crysVol = geo->MakeBox("GammaCrystal", medCsI, 0.5 * crysW, 0.5 * crysW, 0.5 * crysL);
  crysVol->SetLineColor(kOrange + 1);

  Int_t cid = 0;
  for (Int_t r = 0; r < cfg.gammaRows; ++r) {
    for (Int_t c = 0; c < cfg.gammaCols; ++c) {
      // Omit top-left corner (r=0, c=0; corresponds to copyNo=12 in gammaSim-veto) for 2024 15-crystal era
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
  Double_t x  = cfg.gammaRadiusCm * TMath::Sin(az);
  Double_t z  = cfg.gammaRadiusCm * TMath::Cos(az);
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
            << nVetos << " veto paddles, R=" << cfg.gammaRadiusCm << " cm, az="
            << cfg.gammaAzDeg << " deg, " << cfg.tag << ")" << std::endl;
}

static void BuildNeutronGeo(const CshineGeoConfig& cfg, const char* outFile) {
  TGeoManager* geo = new TGeoManager("CshineNeutronGeo", Form("CSHINE %s Neutron Geometry", cfg.tag.Data()));
  TGeoMedium *medAir, *medVac, *medSi, *medCsI, *medLYSO, *medScint, *medAl, *medGlass, *medBaF2, *medSn;
  BuildCshineMaterials(medAir, medVac, medSi, medCsI, medLYSO, medScint, medAl, medGlass, medBaF2, medSn);

  // +/-650 cm world box comfortably encloses the 2024 LS barrel at R = 513 cm
  TGeoVolume* top = geo->MakeBox("TOP", medAir, 650., 650., 650.);
  geo->SetTopVolume(top);

  TGeoVolume* nTop = new TGeoVolumeAssembly("CshineNeutronTop");
  // Hamamatsu R7724 2-inch PMT (phi = 52 mm) coupled to rear face of each plastic scintillator unit
  TGeoVolume* pmtVol = geo->MakeTube("NeutronPmt", medGlass, 0.0, 2.60, 0.5);
  pmtVol->SetLineColor(kGray + 1);

  std::map<Int_t, TGeoVolume*> unitByDepthMm;
  Int_t unitId = 0;
  for (const NeutronWallSpec& wall : cfg.neutronWalls) {
    Int_t depthMm = TMath::Nint(wall.depthCm * 10.0);
    TGeoVolume* unitAssembly = nullptr;
    auto it = unitByDepthMm.find(depthMm);
    if (it != unitByDepthMm.end()) {
      unitAssembly = it->second;
    } else {
      Double_t halfZ = 0.5 * wall.depthCm;
      TString sName = Form("NeutronScint_%gcm", wall.depthCm);
      TString uName = Form("NeutronUnit_%gcm", wall.depthCm);
      TGeoVolume* scintVol = geo->MakeBox(sName.Data(), medScint, 7.5, 7.5, halfZ);
      scintVol->SetLineColor(kGreen + 2);
      unitAssembly = new TGeoVolumeAssembly(uName.Data());
      unitAssembly->AddNode(scintVol, 0, new TGeoTranslation(0., 0., 0.));
      unitAssembly->AddNode(pmtVol,   0, new TGeoTranslation(0., 0., halfZ + 0.55));
      unitByDepthMm[depthMm] = unitAssembly;
    }

    for (const TVector3& p : wall.unitCentersCm) {
      nTop->AddNode(unitAssembly, unitId, MakeRadialTransform(p.X(), p.Y(), p.Z(), Form("n_rot_%d", unitId)));
      ++unitId;
    }
  }

  // Optional 2024 Liquid Scintillator neutron barrel (phi 34.8 cm x 102 cm + two 8-inch PMTs)
  // at R = 513 cm, theta_lab = 80 deg on beam-RIGHT (NIMA 1070 Sec. 4.1).
  // Kept distinct from NeutronScint so the 20-unit plastic neutron array TOF/wall indexing stays exact.
  if (cfg.addLsBarrel) {
    TGeoVolume* lsAssembly = new TGeoVolumeAssembly("LsBarrelAssembly");
    TGeoVolume* lsScint = geo->MakeTube("LsBarrelScint", medScint, 0.0, 17.4, 51.0);
    lsScint->SetLineColor(kTeal + 2);
    TGeoVolume* lsPmt = geo->MakeTube("LsBarrelPmt", medGlass, 0.0, 10.16, 8.0);
    lsPmt->SetLineColor(kGray + 2);
    TGeoRotation* lsAxisRot = new TGeoRotation("ls_axis_rot");
    lsAxisRot->RotateY(90.0); // orient 102 cm barrel axis horizontally (tangential to target)
    lsAssembly->AddNode(lsScint, 0, lsAxisRot);
    lsAssembly->AddNode(lsPmt,   0, new TGeoCombiTrans( 59.05, 0., 0., lsAxisRot));
    lsAssembly->AddNode(lsPmt,   1, new TGeoCombiTrans(-59.05, 0., 0., lsAxisRot));

    TVector3 lsPos = SphericalToLab(513.0, 80.0, 90.0);
    nTop->AddNode(lsAssembly, 0, MakeRadialTransform(lsPos.X(), lsPos.Y(), lsPos.Z(), "ls_barrel_rot"));
  }

  top->AddNode(nTop, 0);
  geo->CloseGeometry();
  geo->CheckOverlaps(0.001);
  geo->PrintOverlaps();
  TFile* f = TFile::Open(outFile, "RECREATE");
  top->Write();
  f->Close();
  delete geo;
  std::cout << "[OK] Wrote " << outFile << " (" << unitId << " Neutron units"
            << (cfg.addLsBarrel ? " + 1 LS barrel at R=513 cm" : "") << ", " << cfg.tag << ")" << std::endl;
}

static void BuildT0MultiGeo(const CshineGeoConfig& cfg, const char* outFile) {
  TGeoManager* geo = new TGeoManager("CshineT0MultiGeo", Form("CSHINE %s T0/Multi Geometry", cfg.tag.Data()));
  TGeoMedium *medAir, *medVac, *medSi, *medCsI, *medLYSO, *medScint, *medAl, *medGlass, *medBaF2, *medSn;
  BuildCshineMaterials(medAir, medVac, medSi, medCsI, medLYSO, medScint, medAl, medGlass, medBaF2, medSn);

  TGeoVolume* top = geo->MakeBox("TOP", medVac, 500., 500., 500.);
  geo->SetTopVolume(top);

  TGeoVolume* tmTop = new TGeoVolumeAssembly("CshineT0MultiTop");

  // 4 BaF2 T0 start counters at exact NIMA 1070 Table 1 positions (R=18 cm, theta=145 deg, phi=+/-57,+/-112 deg)
  TGeoVolume* t0Vol = geo->MakeTube("T0Crystal", medBaF2, 0.0, 2.0, 2.5);
  t0Vol->SetLineColor(kYellow + 1);
  Int_t t0Id = 0;
  for (const SphericalPos& sp : cfg.t0Placements) {
    TVector3 p = SphericalToLab(sp.rCm, sp.thetaLabDeg, sp.phiLabDeg);
    tmTop->AddNode(t0Vol, t0Id, MakeRadialTransform(p.X(), p.Y(), p.Z(), Form("t0_rot_%d", t0Id)));
    ++t0Id;
  }

  // Forward small CsI(Tl) Multiplicity Array ("Little Gamma", PRC 113, 044613 Sec. II):
  //   Two 4x8 modules (64 crystals total) of 1x1x5 cm^3 CsI(Tl) + rear PMT, left and right of beam
  //   at forward angles inside the LSC (z = +50 cm, x = +/-10 cm, theta ~ 11.3 deg).
  //   Each crystal is wrapped in a MultiUnit assembly so CshineT0Multi::CurrentVolOffID(1, unitID) -> 0..63.
  TGeoVolume* mScintVol = geo->MakeBox("MultiScint", medCsI, 0.5, 0.5, 2.5);
  mScintVol->SetLineColor(kAzure + 7);
  TGeoVolume* mPmtVol = geo->MakeTube("MultiPmt", medGlass, 0.0, 0.45, 1.5);
  mPmtVol->SetLineColor(kCyan + 2);
  TGeoVolume* mUnit = new TGeoVolumeAssembly("MultiUnit");
  mUnit->AddNode(mScintVol, 0, new TGeoTranslation(0., 0., 0.0));
  mUnit->AddNode(mPmtVol,   0, new TGeoTranslation(0., 0., 4.05));

  const Double_t mPitch = 1.1; // 1.0 cm crystal + 1.0 mm wrapping/gap
  const Double_t modCenters[2][3] = {
    {-10.0, 0.0, 50.0}, // beam-RIGHT 4x8 module
    { 10.0, 0.0, 50.0}  // beam-LEFT  4x8 module
  };
  Int_t multiId = 0;
  for (Int_t side = 0; side < 2; ++side) {
    TVector3 cPos(modCenters[side][0], modCenters[side][1], modCenters[side][2]);
    TVector3 w = cPos.Unit();
    TVector3 up(0., 1., 0.);
    TVector3 u = up.Cross(w).Unit();
    TVector3 v = w.Cross(u).Unit();
    Double_t rotMatrix[9] = {
      u.X(), v.X(), w.X(),
      u.Y(), v.Y(), w.Y(),
      u.Z(), v.Z(), w.Z()
    };
    TGeoRotation* modRot = new TGeoRotation(Form("multi_mod_rot_%d", side));
    modRot->SetMatrix(rotMatrix);

    for (Int_t r = 0; r < 8; ++r) {
      for (Int_t c = 0; c < 4; ++c) {
        Double_t lx = (c - 1.5) * mPitch;
        Double_t ly = (r - 3.5) * mPitch;
        TVector3 pos = cPos + lx * u + ly * v;
        tmTop->AddNode(mUnit, multiId, new TGeoCombiTrans(pos.X(), pos.Y(), pos.Z(), modRot));
        ++multiId;
      }
    }
  }

  top->AddNode(tmTop, 0);
  geo->CloseGeometry();
  geo->CheckOverlaps(0.001);
  geo->PrintOverlaps();
  TFile* f = TFile::Open(outFile, "RECREATE");
  top->Write();
  f->Close();
  delete geo;
  std::cout << "[OK] Wrote " << outFile << " (" << t0Id << " BaF2 T0 + " << multiId
            << " forward CsI Multiplicity units, " << cfg.tag << ")" << std::endl;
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
