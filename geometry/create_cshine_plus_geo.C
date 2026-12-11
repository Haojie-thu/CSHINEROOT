// Macro to generate CSHINE+ (v2026_plus) detector ROOT geometries:
//   - geometry/cshine_plus_ssd.root     : 12 SSDT telescopes (L1 Si + L2 DSSD + 3x3 CsI) + Al chamber shell
//   - geometry/cshine_plus_gamma.root   : 4x4 Gamma EMC (LYSO crystals)
//   - geometry/cshine_plus_neutron.root : 3x20 Curved Neutron Walls (60 plastic scintillators)
//   - geometry/cshine_plus_t0multi.root : 4 BaF2 T0 start-time counters + 4 upstream Multiplicity units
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
#include <iostream>

TGeoCombiTrans* MakeRadialTransform(Double_t x, Double_t y, Double_t z, const char* name) {
  // Local +Z points radially outward from origin (0,0,0), so incident face is at local -Z.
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

void BuildMaterials(TGeoMedium*& medAir, TGeoMedium*& medVac, TGeoMedium*& medSi,
                    TGeoMedium*& medCsI, TGeoMedium*& medLYSO, TGeoMedium*& medScint,
                    TGeoMedium*& medAl, TGeoMedium*& medGlass, TGeoMedium*& medBaF2) {
  // Elements
  TGeoElement* elH  = new TGeoElement("H",  "Hydrogen",   1,   1.008);
  TGeoElement* elC  = new TGeoElement("C",  "Carbon",     6,  12.011);
  TGeoElement* elN  = new TGeoElement("N",  "Nitrogen",   7,  14.007);
  TGeoElement* elO  = new TGeoElement("O",  "Oxygen",     8,  15.999);
  TGeoElement* elF  = new TGeoElement("F",  "Fluorine",   9,  18.998);
  TGeoElement* elAl = new TGeoElement("Al", "Aluminum",  13,  26.982);
  TGeoElement* elSi = new TGeoElement("Si", "Silicon",   14,  28.086);
  TGeoElement* elY  = new TGeoElement("Y",  "Yttrium",   39,  88.906);
  TGeoElement* elI  = new TGeoElement("I",  "Iodine",    53, 126.904);
  TGeoElement* elCs = new TGeoElement("Cs", "Cesium",    55, 132.905);
  TGeoElement* elBa = new TGeoElement("Ba", "Barium",    56, 137.327);
  TGeoElement* elLu = new TGeoElement("Lu", "Lutetium",  71, 174.967);
  TGeoElement* elB  = new TGeoElement("B",  "Boron",      5,  10.811);
  TGeoElement* elNa = new TGeoElement("Na", "Sodium",    11,  22.990);

  // Air
  TGeoMixture* matAir = new TGeoMixture("CshineAir", 2, 0.001205);
  matAir->AddElement(elN, 0.78);
  matAir->AddElement(elO, 0.22);
  medAir = new TGeoMedium("CshineAir", 1, matAir);

  // Vacuum
  TGeoMixture* matVac = new TGeoMixture("CshineVac", 2, 1.e-16);
  matVac->AddElement(elN, 0.78);
  matVac->AddElement(elO, 0.22);
  medVac = new TGeoMedium("CshineVac", 2, matVac);

  // Silicon
  TGeoMaterial* matSi = new TGeoMaterial("CshineSi", 28.086, 14, 2.33);
  medSi = new TGeoMedium("CshineSi", 3, matSi);

  // CsI(Tl)
  TGeoMixture* matCsI = new TGeoMixture("CshineCsI", 2, 4.51);
  matCsI->AddElement(elCs, 1);
  matCsI->AddElement(elI,  1);
  medCsI = new TGeoMedium("CshineCsI", 4, matCsI);

  // LYSO: Lu1.8 Y0.2 Si O5 (rho = 7.1 g/cm3)
  TGeoMixture* matLYSO = new TGeoMixture("CshineLYSO", 4, 7.10);
  matLYSO->AddElement(elLu, 0.7145);
  matLYSO->AddElement(elY,  0.0403);
  matLYSO->AddElement(elSi, 0.0637);
  matLYSO->AddElement(elO,  0.1815);
  medLYSO = new TGeoMedium("CshineLYSO", 5, matLYSO);

  // Plastic Scintillator Polystyrene (C8H8, rho = 1.03 g/cm3)
  TGeoMixture* matScint = new TGeoMixture("CshinePlasticScint", 2, 1.03);
  matScint->AddElement(elC, 8);
  matScint->AddElement(elH, 8);
  medScint = new TGeoMedium("CshinePlasticScint", 6, matScint);

  // Aluminum
  TGeoMaterial* matAl = new TGeoMaterial("CshineAl", 26.982, 13, 2.70);
  medAl = new TGeoMedium("CshineAl", 7, matAl);

  // Pyrex Glass (for PMT window/housing approximation)
  TGeoMixture* matGlass = new TGeoMixture("CshinePyrex", 5, 2.23);
  matGlass->AddElement(elB,  0.040);
  matGlass->AddElement(elO,  0.540);
  matGlass->AddElement(elNa, 0.028);
  matGlass->AddElement(elAl, 0.012);
  matGlass->AddElement(elSi, 0.380);
  medGlass = new TGeoMedium("CshinePyrex", 8, matGlass);

  // BaF2 fast scintillator (for T0 start-time counters, rho = 4.89 g/cm3)
  TGeoMixture* matBaF2 = new TGeoMixture("CshineBaF2", 2, 4.89);
  matBaF2->AddElement(elBa, 1);
  matBaF2->AddElement(elF,  2);
  medBaF2 = new TGeoMedium("CshineBaF2", 9, matBaF2);
}

void CreateSsdGeo(const char* outFile) {
  TGeoManager* geo = new TGeoManager("CshineSsdGeo", "CSHINE+ 12-SSDT Geometry");
  TGeoMedium *medAir, *medVac, *medSi, *medCsI, *medLYSO, *medScint, *medAl, *medGlass, *medBaF2;
  BuildMaterials(medAir, medVac, medSi, medCsI, medLYSO, medScint, medAl, medGlass, medBaF2);

  TGeoVolume* top = geo->MakeBox("TOP", medVac, 500., 500., 500.);
  geo->SetTopVolume(top);

  TGeoVolume* ssdTop = new TGeoVolumeAssembly("CshineSsdTop");

  // Single SSDT module assembly (local +Z radially outward)
  // L1 Si: 6.4 x 6.4 x 0.030 cm at z = -5.0 cm
  // L2 DSSD: 6.4 x 6.4 x 0.100 cm at z = -3.8 cm
  // L3 CsI: 3x3 array of 2.15 x 2.15 x 5.0 cm (pitch 2.20 cm) at z = 0.0 cm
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
      Int_t csiId = r * 3 + c;
      Double_t cx = (c - 1) * csiPitch;
      Double_t cy = (1 - r) * csiPitch;
      telVol->AddNode(csiVol, csiId, new TGeoTranslation(cx, cy, 0.0));
    }
  }

  // Hollow cylindrical aluminum target chamber shell (cave.geo is vacuum, so all inner
  // detectors -- SSDTs, T0/Multi, and future RCC/target -- share true vacuum with zero
  // sibling volume overlaps while outgoing neutrons/gammas traverse the 5 mm Al shell).
  // Axis along +Y (RotateX(90 deg)): R_in = 54.5 cm, R_out = 55.0 cm, half-height = 30.0 cm.
  TGeoVolume* chamberShell = new TGeoVolumeAssembly("TargetChamberAl");
  TGeoVolume* chamberWall  = geo->MakeTube("TargetChamberWall",   medAl, 54.5, 55.0, 29.5);
  TGeoVolume* chamberCap   = geo->MakeTube("TargetChamberEndCap", medAl,  0.0, 55.0,  0.25);
  chamberWall->SetLineColor(kGray + 1);
  chamberWall->SetTransparency(82);
  chamberCap->SetLineColor(kGray + 1);
  chamberCap->SetTransparency(82);
  chamberShell->AddNode(chamberWall, 0);
  chamberShell->AddNode(chamberCap,  0, new TGeoTranslation(0., 0.,  29.75));
  chamberShell->AddNode(chamberCap,  1, new TGeoTranslation(0., 0., -29.75));

  TGeoRotation* chamberRot = new TGeoRotation("chamber_rot");
  chamberRot->RotateX(90.0);
  ssdTop->AddNode(chamberShell, 0, chamberRot);

  // 12 telescopes matching CSHINE+ layout (in vacuum inside the hollow Al chamber shell)
  const Double_t azDeg[6] = {34., 58., 82., -34., -58., -82.};
  const Double_t elDeg[2] = {-13., 18.};
  const Double_t R_SSDT = 35.5; // cm

  Int_t telId = 0;
  for (Int_t ia = 0; ia < 6; ++ia) {
    for (Int_t ie = 0; ie < 2; ++ie) {
      Double_t az = azDeg[ia] * TMath::DegToRad();
      Double_t el = elDeg[ie] * TMath::DegToRad();
      Double_t x = R_SSDT * TMath::Cos(el) * TMath::Sin(az);
      Double_t y = R_SSDT * TMath::Sin(el);
      Double_t z = R_SSDT * TMath::Cos(el) * TMath::Cos(az);
      TGeoCombiTrans* tr = MakeRadialTransform(x, y, z, Form("ssd_rot_%d", telId));
      ssdTop->AddNode(telVol, telId, tr);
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
  std::cout << "[OK] Wrote " << outFile << " (" << telId << " SSDT modules)" << std::endl;
}

void CreateGammaGeo(const char* outFile) {
  TGeoManager* geo = new TGeoManager("CshineGammaGeo", "CSHINE+ 4x4 Gamma EMC Geometry");
  TGeoMedium *medAir, *medVac, *medSi, *medCsI, *medLYSO, *medScint, *medAl, *medGlass, *medBaF2;
  BuildMaterials(medAir, medVac, medSi, medCsI, medLYSO, medScint, medAl, medGlass, medBaF2);

  TGeoVolume* top = geo->MakeBox("TOP", medAir, 500., 500., 500.);
  geo->SetTopVolume(top);

  TGeoVolume* gammaTop = new TGeoVolumeAssembly("CshineGammaTop");
  TGeoVolume* emcAssembly = new TGeoVolumeAssembly("GammaEmcAssembly");

  // 4x4 LYSO crystal array: 3.0 x 3.0 x 12.0 cm each, pitch 3.015 cm
  TGeoVolume* crysVol = geo->MakeBox("GammaCrystal", medLYSO, 1.5, 1.5, 6.0);
  crysVol->SetLineColor(kOrange + 1);

  const Double_t pitch = 3.015;
  Int_t cid = 0;
  for (Int_t r = 0; r < 4; ++r) {
    for (Int_t c = 0; c < 4; ++c) {
      Double_t cx = (c - 1.5) * pitch;
      Double_t cy = (1.5 - r) * pitch;
      emcAssembly->AddNode(crysVol, cid, new TGeoTranslation(cx, cy, 0.0));
      ++cid;
    }
  }

  // Left-wing placement: az = +108 deg, R = 106.0 cm, y = -16.5 cm
  const Double_t az = 108.0 * TMath::DegToRad();
  const Double_t R_EMC = 106.0;
  const Double_t yEmc = -16.5;
  Double_t x = R_EMC * TMath::Sin(az);
  Double_t z = R_EMC * TMath::Cos(az);
  TGeoCombiTrans* tr = MakeRadialTransform(x, yEmc, z, "gamma_emc_rot");
  gammaTop->AddNode(emcAssembly, 0, tr);

  top->AddNode(gammaTop, 0);
  geo->CloseGeometry();
  geo->CheckOverlaps(0.001);
  geo->PrintOverlaps();

  TFile* f = TFile::Open(outFile, "RECREATE");
  top->Write();
  f->Close();
  delete geo;
  std::cout << "[OK] Wrote " << outFile << " (" << cid << " Gamma crystals)" << std::endl;
}

void CreateNeutronGeo(const char* outFile) {
  TGeoManager* geo = new TGeoManager("CshineNeutronGeo", "CSHINE+ 3x20 Neutron Array Geometry");
  TGeoMedium *medAir, *medVac, *medSi, *medCsI, *medLYSO, *medScint, *medAl, *medGlass, *medBaF2;
  BuildMaterials(medAir, medVac, medSi, medCsI, medLYSO, medScint, medAl, medGlass, medBaF2);

  TGeoVolume* top = geo->MakeBox("TOP", medAir, 500., 500., 500.);
  geo->SetTopVolume(top);

  TGeoVolume* nTop = new TGeoVolumeAssembly("CshineNeutronTop");

  // Single plastic scintillator unit: 15 x 15 x 15 cm3 + rear 5.1 cm dia x 1.0 cm Pyrex PMT window
  TGeoVolume* scintVol = geo->MakeBox("NeutronScint", medScint, 7.5, 7.5, 7.5);
  scintVol->SetLineColor(kGreen + 2);

  TGeoVolume* pmtVol = geo->MakeTube("NeutronPmt", medGlass, 0.0, 2.55, 0.5);
  pmtVol->SetLineColor(kGray + 1);

  TGeoVolume* unitAssembly = new TGeoVolumeAssembly("NeutronUnit");
  unitAssembly->AddNode(scintVol, 0, new TGeoTranslation(0., 0., 0.));
  unitAssembly->AddNode(pmtVol,   0, new TGeoTranslation(0., 0., 8.05));

  // 3 curved walls x 5 cols x 4 rows = 60 units
  const Double_t wallAzCenter[3] = {38.0, -38.0, -96.0};
  const Double_t azStep = 10.5;
  const Double_t R_NEUTRON = 114.0; // cm
  const Double_t rowYs[4] = {-25.5, -8.5, 8.5, 25.5}; // cm

  Int_t unitId = 0;
  for (Int_t w = 0; w < 3; ++w) {
    for (Int_t col = -2; col <= 2; ++col) {
      Double_t az = (wallAzCenter[w] + col * azStep) * TMath::DegToRad();
      Double_t x = R_NEUTRON * TMath::Sin(az);
      Double_t z = R_NEUTRON * TMath::Cos(az);
      for (Int_t row = 0; row < 4; ++row) {
        Double_t y = rowYs[row];
        TGeoCombiTrans* tr = MakeRadialTransform(x, y, z, Form("n_rot_%d", unitId));
        nTop->AddNode(unitAssembly, unitId, tr);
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
  std::cout << "[OK] Wrote " << outFile << " (" << unitId << " Neutron units)" << std::endl;
}

void CreateT0MultiGeo(const char* outFile) {
  TGeoManager* geo = new TGeoManager("CshineT0MultiGeo", "CSHINE+ T0 & Multiplicity Array Geometry");
  TGeoMedium *medAir, *medVac, *medSi, *medCsI, *medLYSO, *medScint, *medAl, *medGlass, *medBaF2;
  BuildMaterials(medAir, medVac, medSi, medCsI, medLYSO, medScint, medAl, medGlass, medBaF2);

  TGeoVolume* top = geo->MakeBox("TOP", medVac, 500., 500., 500.);
  geo->SetTopVolume(top);

  TGeoVolume* tmTop = new TGeoVolumeAssembly("CshineT0MultiTop");

  // 1. Four compact BaF2 T0 start-time counters (R = 2.0 cm, length = 5.0 cm)
  //    Placed at R = 22.0 cm, az = +-125 deg, el = +-22 deg (radially aimed at target,
  //    clearing SSDTs at z > 0 and upstream Multiplicity units at z = -25.5 cm).
  TGeoVolume* t0Vol = geo->MakeTube("T0Crystal", medBaF2, 0.0, 2.0, 2.5);
  t0Vol->SetLineColor(kYellow + 1);
  const Double_t t0AzDeg[2] = {125., -125.};
  const Double_t t0ElDeg[2] = {-22., 22.};
  const Double_t R_T0 = 22.0; // cm

  Int_t t0Id = 0;
  for (Int_t ia = 0; ia < 2; ++ia) {
    for (Int_t ie = 0; ie < 2; ++ie) {
      Double_t az = t0AzDeg[ia] * TMath::DegToRad();
      Double_t el = t0ElDeg[ie] * TMath::DegToRad();
      Double_t x = R_T0 * TMath::Cos(el) * TMath::Sin(az);
      Double_t y = R_T0 * TMath::Sin(el);
      Double_t z = R_T0 * TMath::Cos(el) * TMath::Cos(az);
      TGeoCombiTrans* tr = MakeRadialTransform(x, y, z, Form("t0_rot_%d", t0Id));
      tmTop->AddNode(t0Vol, t0Id, tr);
      ++t0Id;
    }
  }

  // 2. Four upstream near-beam Multiplicity units (matching CSHINE+ 3D layout:
  //    9.2 x 9.2 x 9.6 cm3 plastic scintillator + rear cylindrical PMT/SiPM housing)
  TGeoVolume* mScintVol = geo->MakeBox("MultiScint", medScint, 4.6, 4.6, 4.8);
  mScintVol->SetLineColor(kAzure + 7);
  TGeoVolume* mPmtVol = geo->MakeTube("MultiPmt", medGlass, 0.0, 3.2, 3.25);
  mPmtVol->SetLineColor(kCyan + 2);

  TGeoVolume* mUnit = new TGeoVolumeAssembly("MultiUnit");
  mUnit->AddNode(mScintVol, 0, new TGeoTranslation(0., 0.,  0.0));
  mUnit->AddNode(mPmtVol,   0, new TGeoTranslation(0., 0., -8.05));

  const Double_t mPos[4][3] = {
    {-9.6, -5.8, -25.5},
    {-9.6,  4.6, -25.5},
    { 9.6, -5.8, -25.5},
    { 9.6,  4.6, -25.5}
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
  std::cout << "[OK] Wrote " << outFile << " (" << t0Id << " T0 + 4 Multiplicity units)" << std::endl;
}

void create_cshine_plus_geo() {
  TString outDir = gSystem->Getenv("VMCWORKDIR");
  if (outDir.IsNull()) outDir = ".";
  outDir += "/geometry";

  CreateSsdGeo(Form("%s/cshine_plus_ssd.root", outDir.Data()));
  CreateGammaGeo(Form("%s/cshine_plus_gamma.root", outDir.Data()));
  CreateNeutronGeo(Form("%s/cshine_plus_neutron.root", outDir.Data()));
  CreateT0MultiGeo(Form("%s/cshine_plus_t0multi.root", outDir.Data()));
}
