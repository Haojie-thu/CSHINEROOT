// Export VSCode-friendly visualization artifacts from a CSHINEROOT simulation file:
//   1) <outDir>/cshine_vis_summary.root : FAIRGeom + energy/light/hit histograms (for VSCode ROOT Viewer)
//   2) <outDir>/cshine_layout_hits.png  : 4-panel static overview (XZ top, XY front, hit spectrum, hit map)
//   3) <outDir>/cshine_vis_3d.html      : standalone interactive 3D HTML viewer with true 3D shaded boxes

#include "TFile.h"
#include "TTree.h"
#include "TClonesArray.h"
#include "TCanvas.h"
#include "TH1D.h"
#include "TH2D.h"
#include "TGraph.h"
#include "TPolyLine.h"
#include "TLegend.h"
#include "TLatex.h"
#include "TStyle.h"
#include "TGeoManager.h"
#include "TGeoNode.h"
#include "TGeoBBox.h"
#include "TGeoMatrix.h"
#include "TVirtualGeoTrack.h"
#include "TMath.h"
#include "TSystem.h"
#include <array>
#include <fstream>
#include <vector>
#include <iostream>

struct Hit3D { double x, y, z, val; int det; }; // det: 1=SSD, 2=Gamma, 3=Neutron, 4=T0/Multi
struct Box3D {
  double cx, cy, cz, hx, hy, hz;
  double ux, uy, uz, vx, vy, vz, wx, wy, wz;
  int r, g, b;
  const char* edge;
  const char* group;
  double alpha;
};

void export_vis(TString simFile = "build/single_test/single_sim.root",
                TString parFile = "build/single_test/single_par.root",
                TString outDir  = "build/single_test") {
  gSystem->mkdir(outDir.Data(), kTRUE);
  gStyle->SetOptStat(1110);

  TFile* fSim = TFile::Open(simFile, "READ");
  if (!fSim || fSim->IsZombie()) {
    std::cerr << "[ERROR] Cannot open " << simFile << std::endl;
    return;
  }
  TTree* tree = static_cast<TTree*>(fSim->Get("cbmsim"));
  if (!tree) {
    std::cerr << "[ERROR] No cbmsim tree in " << simFile << std::endl;
    return;
  }

  TClonesArray* ssdPts = nullptr;
  TClonesArray* gamPts = nullptr;
  TClonesArray* neuPts = nullptr;
  TClonesArray* tmPts  = nullptr;
  TClonesArray* geoTrks = nullptr;
  if (tree->GetBranch("CshineSsdPoint"))     tree->SetBranchAddress("CshineSsdPoint",     &ssdPts);
  if (tree->GetBranch("CshineGammaPoint"))   tree->SetBranchAddress("CshineGammaPoint",   &gamPts);
  if (tree->GetBranch("CshineNeutronPoint")) tree->SetBranchAddress("CshineNeutronPoint", &neuPts);
  if (tree->GetBranch("CshineT0MultiPoint")) tree->SetBranchAddress("CshineT0MultiPoint", &tmPts);
  if (tree->GetBranch("GeoTracks"))          tree->SetBranchAddress("GeoTracks",          &geoTrks);

  TH1D* hSsdE = new TH1D("hSsdE", "SSD Energy Deposit;E_{dep} (MeV);Counts", 80, 0, 80);
  TH1D* hGamE = new TH1D("hGamE", "Gamma EMC Energy Deposit;E_{dep} (MeV);Counts", 80, 0, 80);
  TH1D* hNeuL = new TH1D("hNeuL", "Neutron Birks Light Output;L (MeVee);Counts", 80, 0, 40);
  TH2D* hXZ   = new TH2D("hHitXZ", "CSHINE+ Top View (X-Z) & Hits;Z (cm);X (cm)", 160, -160, 160, 160, -160, 160);
  TH2D* hXY   = new TH2D("hHitXY", "CSHINE+ Front View (X-Y) & Hits;X (cm);Y (cm)", 160, -160, 160, 120, -100, 100);

  std::vector<Hit3D> hits;
  std::vector<std::vector<std::array<double, 3>>> tracks;
  std::vector<int> trackPdgs;

  Long64_t nEntries = tree->GetEntries();
  for (Long64_t ev = 0; ev < nEntries; ++ev) {
    tree->GetEntry(ev);
    if (ssdPts) {
      for (Int_t i = 0; i < ssdPts->GetEntriesFast(); ++i) {
        auto* p = static_cast<CshineSsdPoint*>(ssdPts->At(i));
        double e = p->GetEnergyLoss() * 1000.0;
        hSsdE->Fill(e);
        hXZ->Fill(p->GetZ(), p->GetX());
        hXY->Fill(p->GetX(), p->GetY());
        if (hits.size() < 2000) hits.push_back({p->GetX(), p->GetY(), p->GetZ(), e, 1});
      }
    }
    if (gamPts) {
      for (Int_t i = 0; i < gamPts->GetEntriesFast(); ++i) {
        auto* p = static_cast<CshineGammaPoint*>(gamPts->At(i));
        double e = p->GetEnergyLoss() * 1000.0;
        if (!p->IsVeto()) hGamE->Fill(e);
        hXZ->Fill(p->GetZ(), p->GetX());
        hXY->Fill(p->GetX(), p->GetY());
        if (hits.size() < 2000) hits.push_back({p->GetX(), p->GetY(), p->GetZ(), e, 2});
      }
    }
    if (neuPts) {
      for (Int_t i = 0; i < neuPts->GetEntriesFast(); ++i) {
        auto* p = static_cast<CshineNeutronPoint*>(neuPts->At(i));
        double l = p->GetLightYield();
        hNeuL->Fill(l);
        hXZ->Fill(p->GetZ(), p->GetX());
        hXY->Fill(p->GetX(), p->GetY());
        if (hits.size() < 2000) hits.push_back({p->GetX(), p->GetY(), p->GetZ(), l, 3});
      }
    }
    if (tmPts) {
      for (Int_t i = 0; i < tmPts->GetEntriesFast(); ++i) {
        auto* p = static_cast<CshineT0MultiPoint*>(tmPts->At(i));
        double e = p->GetEnergyLoss() * 1000.0;
        hXZ->Fill(p->GetZ(), p->GetX());
        hXY->Fill(p->GetX(), p->GetY());
        if (hits.size() < 2000) hits.push_back({p->GetX(), p->GetY(), p->GetZ(), e, 4});
      }
    }
    if (geoTrks && tracks.size() < 250) {
      for (Int_t i = 0; i < geoTrks->GetEntriesFast() && tracks.size() < 250; ++i) {
        auto* trk = static_cast<TVirtualGeoTrack*>(geoTrks->At(i));
        if (!trk || trk->GetNpoints() < 2) continue;
        std::vector<std::array<double, 3>> pts;
        Int_t np = trk->GetNpoints();
        Int_t step = (np > 40) ? (np / 40) : 1;
        for (Int_t k = 0; k < np; k += step) {
          Double_t x, y, z, t;
          trk->GetPoint(k, x, y, z, t);
          pts.push_back({x, y, z});
        }
        Double_t x, y, z, t;
        trk->GetPoint(np - 1, x, y, z, t);
        pts.push_back({x, y, z});
        tracks.push_back(pts);
        trackPdgs.push_back(trk->GetPDG());
      }
    }
  }

  // ---- 1. Save VSCode-viewable summary ROOT file (including FAIRGeom if available) ----
  TString sumRoot = Form("%s/cshine_vis_summary.root", outDir.Data());
  TFile* fOut = TFile::Open(sumRoot, "RECREATE");
  hSsdE->Write();
  hGamE->Write();
  hNeuL->Write();
  hXZ->Write();
  hXY->Write();
  TString fullGeoFile = Form("%s/cshine_plus_full_geo.root", outDir.Data());
  TGeoManager* geomToSave = nullptr;
  if (!gSystem->AccessPathName(fullGeoFile.Data())) {
    TFile* fGeo = TFile::Open(fullGeoFile.Data(), "READ");
    if (fGeo && !fGeo->IsZombie()) {
      geomToSave = dynamic_cast<TGeoManager*>(fGeo->Get("FAIRGeom"));
      if (geomToSave) {
        fOut->cd();
        geomToSave->Write("FAIRGeom");
      }
      fGeo->Close();
    }
  }
  std::vector<Box3D> detBoxes;
  auto extractBoxes = [&](TGeoManager* gm) {
    if (!gm || !gm->GetTopVolume()) return;
    TGeoIterator next(gm->GetTopVolume());
    TGeoNode* node = nullptr;
    while ((node = next())) {
      TString vname = node->GetVolume()->GetName();
      int r = 0, g = 0, b = 0;
      const char* edge = "#ffffff";
      const char* group = nullptr;
      double alpha = 0.85;
      if (vname == "SsdCsI")            { r = 244; g = 114; b = 182; edge = "#fbcfe8"; group = "ssd"; alpha = 0.88; }
      else if (vname == "SsdL1Si")      { r = 236; g =  72; b = 153; edge = "#f9a8d4"; group = "ssd"; alpha = 0.90; }
      else if (vname == "GammaCrystal")           { r = 251; g = 146; b =  60; edge = "#fed7aa"; group = "gam"; alpha = 0.90; }
      else if (vname.BeginsWith("GammaVeto"))     { r = 239; g =  68; b =  68; edge = "#fecaca"; group = "gam"; alpha = 0.55; }
      else if (vname.BeginsWith("NeutronScint")) { r =  52; g = 211; b = 153; edge = "#a7f3d0"; group = "neu"; alpha = 0.82; }
  else if (vname == "LsBarrelScint")         { r =  20; g = 184; b = 166; edge = "#99f6e4"; group = "neu"; alpha = 0.78; }
      else if (vname == "MultiScint")   { r =  56; g = 189; b = 248; edge = "#bae6fd"; group = "tm";  alpha = 0.88; }
      else if (vname == "T0Crystal")    { r = 250; g = 204; b =  21; edge = "#fef08a"; group = "tm";  alpha = 0.92; }
      else continue;

      const TGeoBBox* bb = dynamic_cast<const TGeoBBox*>(node->GetVolume()->GetShape());
      if (!bb) continue;
      const TGeoMatrix* mat = next.GetCurrentMatrix();
      if (!mat) continue;
      const Double_t* tr = mat->GetTranslation();
      const Double_t* rm = mat->GetRotationMatrix();
      detBoxes.push_back({
        tr[0], tr[1], tr[2],
        bb->GetDX(), bb->GetDY(), bb->GetDZ(),
        rm[0], rm[3], rm[6],
        rm[1], rm[4], rm[7],
        rm[2], rm[5], rm[8],
        r, g, b, edge, group, alpha
      });
    }
  };

  if (geomToSave) {
    extractBoxes(geomToSave);
  } else {
    TFile* fPar = TFile::Open(parFile, "READ");
    if (fPar && !fPar->IsZombie()) {
      TGeoManager* gmPar = dynamic_cast<TGeoManager*>(fPar->Get("FAIRGeom"));
      if (gmPar) {
        fOut->cd();
        gmPar->Write("FAIRGeom");
        extractBoxes(gmPar);
      }
      fPar->Close();
    }
  }
  fOut->Close();

  // ---- 2. Render 4-panel PNG for instant VSCode preview ----
  TCanvas* c = new TCanvas("cVis", "CSHINE+ Quick Visualization", 1400, 1000);
  c->Divide(2, 2);

  // Panel 1: XZ Top View with detector footprints + tracks + hits
  c->cd(1);
  gPad->SetGrid();
  TH2D* frameXZ = new TH2D("frameXZ", "CSHINE+ Top View (Z-X) with Tracks & Hits;Z (cm);X (cm)", 10, -160, 250, 10, -250, 220);
  frameXZ->SetStats(0);
  frameXZ->Draw();

  // Vacuum target chamber outline (RIBLL1 LSC, R=75 cm)
  TPolyLine* chRing = new TPolyLine();
  for (int k = 0; k <= 72; ++k) {
    double a = k * TMath::TwoPi() / 72.0;
    chRing->SetNextPoint(75.0 * TMath::Cos(a), 75.0 * TMath::Sin(a));
  }
  chRing->SetLineColor(kGray + 1);
  chRing->SetLineStyle(2);
  chRing->SetLineWidth(1);
  chRing->Draw("SAME");

  // SSDT positions (R=42.0 cm, theta=30,46,62 deg on beam-RIGHT and beam-LEFT)
  const double ssdTh[3] = {30., 46., 62.};
  TGraph* gSsdPos = new TGraph();
  int spIdx = 0;
  for (double sign : {-1.0, 1.0}) {
    for (int i = 0; i < 3; ++i) {
      double th = ssdTh[i] * TMath::DegToRad();
      gSsdPos->SetPoint(spIdx++, 42.0 * TMath::Cos(th), sign * 42.0 * TMath::Sin(th) * TMath::Sin(62. * TMath::DegToRad()));
    }
  }
  gSsdPos->SetMarkerStyle(21); gSsdPos->SetMarkerColor(kPink + 1); gSsdPos->SetMarkerSize(1.3);
  gSsdPos->Draw("P SAME");

  // BaF2 T0 (R=18 cm, theta=145 deg) & forward 2x(4x8) CsI Multiplicity (z=+50 cm, x=+/-10 cm)
  TGraph* gTmPos = new TGraph();
  int tmIdx = 0;
  for (double phd : {-57., -112., 57., 112.}) {
    double th = 145.0 * TMath::DegToRad();
    double ph = phd   * TMath::DegToRad();
    gTmPos->SetPoint(tmIdx++, 18.0 * TMath::Cos(th), -18.0 * TMath::Sin(th) * TMath::Sin(ph));
  }
  gTmPos->SetPoint(tmIdx++, 50.0, -10.0);
  gTmPos->SetPoint(tmIdx++, 50.0,  10.0);
  gTmPos->SetMarkerStyle(33); gTmPos->SetMarkerColor(kAzure + 7); gTmPos->SetMarkerSize(1.5);
  gTmPos->Draw("P SAME");

  // Neutron wall positions (3 walls x 5 cols on R~221 cm spherical frame)
  const double tbl2Th[5] = {29.5, 35.0, 40.5, 46.0, 51.5};
  const double wingAz[5] = {-58., -64., -70., -76., -82.};
  TGraph* gNeuPos = new TGraph();
  int npIdx = 0;
  for (double sign : {-1.0, 1.0}) {
    for (int col = 0; col < 5; ++col) {
      double th = tbl2Th[col] * TMath::DegToRad();
      gNeuPos->SetPoint(npIdx++, 221.4 * TMath::Cos(th), sign * 221.4 * TMath::Sin(th));
    }
  }
  for (int col = 0; col < 5; ++col) {
    double a = wingAz[col] * TMath::DegToRad();
    gNeuPos->SetPoint(npIdx++, 219.5 * TMath::Cos(a), 219.5 * TMath::Sin(a));
  }
  gNeuPos->SetMarkerStyle(21); gNeuPos->SetMarkerColor(kGreen + 2); gNeuPos->SetMarkerSize(1.5);
  gNeuPos->Draw("P SAME");

  // Gamma EMC (az=+110 deg, R=115 cm, y=0)
  TGraph* gGamPos = new TGraph(1);
  gGamPos->SetPoint(0, 115.0 * TMath::Cos(110.0 * TMath::DegToRad()), 115.0 * TMath::Sin(110.0 * TMath::DegToRad()));
  gGamPos->SetMarkerStyle(21); gGamPos->SetMarkerColor(kOrange + 1); gGamPos->SetMarkerSize(1.8);
  gGamPos->Draw("P SAME");

  // Simulated tracks in XZ
  for (size_t i = 0; i < tracks.size(); ++i) {
    TPolyLine* pl = new TPolyLine();
    for (const auto& pt : tracks[i]) pl->SetNextPoint(pt[2], pt[0]);
    int pdg = trackPdgs[i];
    pl->SetLineColor(pdg == 2212 ? kRed : (pdg == 2112 ? kBlue : (pdg == 22 ? kOrange + 7 : kGray + 2)));
    pl->SetLineWidth(1);
    pl->Draw("SAME");
  }

  // Hit points in XZ
  TGraph* gHitsXZ = new TGraph();
  for (size_t i = 0; i < hits.size(); ++i) gHitsXZ->SetPoint(i, hits[i].z, hits[i].x);
  if (gHitsXZ->GetN() > 0) {
    gHitsXZ->SetMarkerStyle(20); gHitsXZ->SetMarkerColor(kRed + 1); gHitsXZ->SetMarkerSize(0.7);
    gHitsXZ->Draw("P SAME");
  }

  TLegend* leg = new TLegend(0.12, 0.63, 0.48, 0.89);
  leg->AddEntry(chRing,  "Vac Chamber (LSC R=75 cm)", "l");
  leg->AddEntry(gSsdPos, "12 SSDT (R=42 cm)", "p");
  leg->AddEntry(gTmPos,  "4 BaF2 T0 + 2x(4x8) CsI Multi", "p");
  leg->AddEntry(gNeuPos, "60 Neutron (R~221 cm)", "p");
  leg->AddEntry(gGamPos, "CsI Gamma + 3 Veto (R=115 cm)", "p");
  leg->AddEntry(gHitsXZ, "MC Hit Points", "p");
  leg->Draw();

  // Panel 2: XY Front View
  c->cd(2);
  gPad->SetGrid();
  TH2D* frameXY = new TH2D("frameXY", "CSHINE+ Front View (X-Y) with Tracks & Hits;X (cm);Y (cm)", 10, -240, 240, 10, -120, 120);
  frameXY->SetStats(0);
  frameXY->Draw();
  for (size_t i = 0; i < tracks.size(); ++i) {
    TPolyLine* pl = new TPolyLine();
    for (const auto& pt : tracks[i]) pl->SetNextPoint(pt[0], pt[1]);
    int pdg = trackPdgs[i];
    pl->SetLineColor(pdg == 2212 ? kRed : (pdg == 2112 ? kBlue : (pdg == 22 ? kOrange + 7 : kGray + 2)));
    pl->Draw("SAME");
  }
  TGraph* gHitsXY = new TGraph();
  for (size_t i = 0; i < hits.size(); ++i) gHitsXY->SetPoint(i, hits[i].x, hits[i].y);
  if (gHitsXY->GetN() > 0) {
    gHitsXY->SetMarkerStyle(20); gHitsXY->SetMarkerColor(kRed + 1); gHitsXY->SetMarkerSize(0.7);
    gHitsXY->Draw("P SAME");
  }

  // Panel 3: SSD & Gamma Energy Deposit
  c->cd(3);
  gPad->SetGrid();
  hSsdE->SetLineColor(kPink + 1); hSsdE->SetLineWidth(2);
  hGamE->SetLineColor(kOrange + 1); hGamE->SetLineWidth(2);
  if (hSsdE->GetEntries() >= hGamE->GetEntries()) {
    hSsdE->Draw();
    if (hGamE->GetEntries() > 0) hGamE->Draw("SAME");
  } else {
    hGamE->Draw();
    if (hSsdE->GetEntries() > 0) hSsdE->Draw("SAME");
  }

  // Panel 4: Neutron Birks Light Output
  c->cd(4);
  gPad->SetGrid();
  hNeuL->SetLineColor(kGreen + 2); hNeuL->SetLineWidth(2);
  hNeuL->Draw();

  TString pngFile = Form("%s/cshine_layout_hits.png", outDir.Data());
  c->SaveAs(pngFile);

  // ---- 3. Export standalone interactive 3D HTML viewer (true 3D shaded boxes, zero CDN) ----
  TString htmlFile = Form("%s/cshine_vis_3d.html", outDir.Data());
  std::ofstream fh(htmlFile.Data());
  fh << "<!DOCTYPE html><html lang='en'><head><meta charset='utf-8'>"
     << "<title>CSHINEROOT Interactive 3D Event Display</title>"
     << "<style>"
     << "body{margin:0;background:#0b1120;color:#e2e8f0;font-family:system-ui,-apple-system,sans-serif;overflow:hidden;user-select:none}"
     << "#hud{position:fixed;top:12px;left:12px;background:rgba(15,23,42,.88);backdrop-filter:blur(6px);"
     << "padding:11px 14px;border:1px solid #334155;border-radius:10px;font-size:12.5px;line-height:1.6;max-width:440px}"
     << "#hud .row{margin-top:6px;display:flex;flex-wrap:wrap;gap:6px;align-items:center}"
     << "#hud button{background:#1e293b;color:#e2e8f0;border:1px solid #475569;border-radius:6px;padding:3px 8px;font-size:11.5px;cursor:pointer}"
     << "#hud button:hover{background:#334155;border-color:#64748b}"
     << "#hud label{cursor:pointer;display:inline-flex;align-items:center;gap:3px;font-size:11.5px}"
     << "canvas{display:block;width:100vw;height:100vh;cursor:grab}"
     << "canvas:active{cursor:grabbing}"
     << "</style></head><body>"
     << "<div id='hud'>"
     << "<b>CSHINE+ Interactive 3D Event Display</b><br>"
     << "<span style='color:#94a3b8;font-size:11.5px'>Left-drag: orbit · Right/Shift-drag: pan · Scroll: zoom · Double-click: reset</span><br>"
     << "<span style='color:#f472b6'>■ SSDT (12)</span> · "
     << "<span style='color:#fb923c'>■ Gamma CsI</span> · "
     << "<span style='color:#ef4444'>■ Veto (3)</span> · "
     << "<span style='color:#34d399'>■ Neutron (3×20)</span> · "
     << "<span style='color:#38bdf8'>■ Multi (4)</span> · "
     << "<span style='color:#facc15'>■ T0 (4)</span><br>"
     << "<span style='color:#ef4444'>● Hits (" << hits.size() << ")</span> · "
     << "Tracks (" << tracks.size() << "): "
     << "<span style='color:#f87171'>— p</span> "
     << "<span style='color:#60a5fa'>— n</span> "
     << "<span style='color:#fbbf24'>— γ</span> "
     << "<span style='color:#cbd5e1'>— ion</span>"
     << "<div class='row'>"
     << "<button onclick='setView(-0.65,0.42)'>3D Iso</button>"
     << "<button onclick='setView(0,1.56)'>Top (X-Z)</button>"
     << "<button onclick='setView(0,0)'>Front (X-Y)</button>"
     << "<button onclick='setView(-1.57,0)'>Side (Y-Z)</button>"
     << "</div>"
     << "<div class='row'>"
     << "<label><input id='chkChamber' type='checkbox' checked>Chamber</label>"
     << "<label><input id='chkSsd' type='checkbox' checked>SSDT</label>"
     << "<label><input id='chkNeu' type='checkbox' checked>Neutron</label>"
     << "<label><input id='chkGam' type='checkbox' checked>Gamma</label>"
     << "<label><input id='chkTm' type='checkbox' checked>T0/Multi</label>"
     << "<label><input id='chkTracks' type='checkbox' checked>Tracks</label>"
     << "<label><input id='chkHits' type='checkbox' checked>Hits</label>"
     << "</div></div>"
     << "<canvas id='cv'></canvas><script>\n";

  fh << "const HITS=[";
  for (size_t i = 0; i < hits.size(); ++i) {
    if (i) fh << ",";
    fh << "[" << hits[i].x << "," << hits[i].y << "," << hits[i].z << "," << hits[i].det << "]";
  }
  fh << "];\nconst RAW_BOXES=[";
  for (size_t i = 0; i < detBoxes.size(); ++i) {
    const auto& bx = detBoxes[i];
    if (i) fh << ",";
    fh << "[" << bx.cx << "," << bx.cy << "," << bx.cz << ","
       << bx.hx << "," << bx.hy << "," << bx.hz << ","
       << bx.ux << "," << bx.uy << "," << bx.uz << ","
       << bx.vx << "," << bx.vy << "," << bx.vz << ","
       << bx.wx << "," << bx.wy << "," << bx.wz << ","
       << bx.r << "," << bx.g << "," << bx.b << ",'"
       << bx.edge << "','" << bx.group << "'," << bx.alpha << "]";
  }
  fh << "];\nconst TRACKS=[";
  for (size_t i = 0; i < tracks.size(); ++i) {
    if (i) fh << ",";
    fh << "{pdg:" << trackPdgs[i] << ",pts:[";
    for (size_t k = 0; k < tracks[i].size(); ++k) {
      if (k) fh << ",";
      fh << "[" << tracks[i][k][0] << "," << tracks[i][k][1] << "," << tracks[i][k][2] << "]";
    }
    fh << "]}";
  }
  fh << "];\n"
     << R"JS(
const cv=document.getElementById('cv'),ctx=cv.getContext('2d');
let W=0,H=0,yaw=-0.65,pitch=0.42,zoom=1.35,panX=0,panY=0;
let dragMode=0,lx=0,ly=0;

function setView(y,p){yaw=y;pitch=p;panX=0;panY=0;draw();}
function resize(){
  const dpr=Math.min(window.devicePixelRatio||1,2);
  W=window.innerWidth; H=window.innerHeight;
  cv.width=Math.floor(W*dpr); cv.height=Math.floor(H*dpr);
  ctx.setTransform(dpr,0,0,dpr,0,0);
  draw();
}
window.onresize=resize;
cv.oncontextmenu=e=>e.preventDefault();
cv.onmousedown=e=>{
  dragMode=(e.button===2||e.shiftKey)?2:1;
  lx=e.clientX; ly=e.clientY;
};
window.onmouseup=()=>dragMode=0;
window.onmousemove=e=>{
  if(!dragMode)return;
  const dx=e.clientX-lx, dy=e.clientY-ly;
  lx=e.clientX; ly=e.clientY;
  if(dragMode===1){
    // Dragging right rotates the front of the scene right; dragging down rotates front down
    yaw += dx*0.007;
    pitch = Math.max(-1.56, Math.min(1.56, pitch + dy*0.007));
  } else {
    panX += dx; panY += dy;
  }
  draw();
};
cv.onwheel=e=>{e.preventDefault();zoom*=e.deltaY>0?0.92:1.08;zoom=Math.max(0.35,Math.min(6,zoom));draw();};
cv.ondblclick=()=>{yaw=-0.65;pitch=0.42;zoom=1.35;panX=0;panY=0;draw();};

const chk={
  chamber:document.getElementById('chkChamber'),
  ssd:document.getElementById('chkSsd'),
  neu:document.getElementById('chkNeu'),
  gam:document.getElementById('chkGam'),
  tm:document.getElementById('chkTm'),
  tracks:document.getElementById('chkTracks'),
  hits:document.getElementById('chkHits')
};
Object.values(chk).forEach(el=>el.onchange=draw);

// Build true 3D oriented boxes (8 vertices + 6 quads) matching CSHINEROOT TGeo dimensions (cm)
function norm(v){const l=Math.hypot(v[0],v[1],v[2])||1;return [v[0]/l,v[1]/l,v[2]/l];}
function cross(a,b){return [a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]];}
function dot(a,b){return a[0]*b[0]+a[1]*b[1]+a[2]*b[2];}

function radialBasis(x,y,z){
  const w=norm([x,y,z]);
  let u=cross([0,1,0],w);
  if(Math.hypot(u[0],u[1],u[2])<1e-5) u=[1,0,0]; else u=norm(u);
  const v=norm(cross(w,u));
  return {u,v,w};
}

const BOXES=[];
function addBox(cx,cy,cz,hx,hy,hz,basis,rgb,edge,group,alpha){
  const {u,v,w}=basis;
  const verts=[];
  for(const sx of [-1,1]) for(const sy of [-1,1]) for(const sz of [-1,1]){
    verts.push([
      cx + sx*hx*u[0] + sy*hy*v[0] + sz*hz*w[0],
      cy + sx*hx*u[1] + sy*hy*v[1] + sz*hz*w[1],
      cz + sx*hx*u[2] + sy*hy*v[2] + sz*hz*w[2]
    ]);
  }
  // 6 outward faces (indices into verts: bit2=x, bit1=y, bit0=z)
  const faces=[
    {idx:[0,2,3,1], n:[-u[0],-u[1],-u[2]]},
    {idx:[4,5,7,6], n:[ u[0], u[1], u[2]]},
    {idx:[0,1,5,4], n:[-v[0],-v[1],-v[2]]},
    {idx:[2,6,7,3], n:[ v[0], v[1], v[2]]},
    {idx:[0,4,6,2], n:[-w[0],-w[1],-w[2]]},
    {idx:[1,3,7,5], n:[ w[0], w[1], w[2]]}
  ];
  BOXES.push({verts,faces,rgb,edge,group,alpha:alpha||0.85});
}

// Build true 3D oriented boxes dynamically extracted from FAIRGeom (TGeoManager)
for(const b of RAW_BOXES){
  addBox(b[0],b[1],b[2], b[3],b[4],b[5],
         {u:[b[6],b[7],b[8]], v:[b[9],b[10],b[11]], w:[b[12],b[13],b[14]]},
         [b[15],b[16],b[17]], b[18], b[19], b[20]);
}

const LIGHT=norm([0.45,0.75,-0.48]);
const CAM_DIST=440;

function toCam(x,y,z){
  const cy=Math.cos(yaw), sy=Math.sin(yaw), cp=Math.cos(pitch), sp=Math.sin(pitch);
  const x1 =  x*cy + z*sy;
  const z1 = -x*sy + z*cy;
  const y2 =  y*cp - z1*sp;
  const z2 =  y*sp + z1*cp;
  return [x1,y2,z2];
}
function projCam(c){
  const denom=Math.max(40, CAM_DIST - c[2]);
  const s=zoom*460/denom;
  return [W/2 + panX + c[0]*s, H/2 + panY - c[1]*s, c[2], s];
}
function proj(x,y,z){ return projCam(toCam(x,y,z)); }

function draw(){
  ctx.fillStyle='#0b1120'; ctx.fillRect(0,0,W,H);

  // Beam axis (+Z) and coordinate triad
  const b0=proj(0,0,-130), b1=proj(0,0,150);
  ctx.strokeStyle='rgba(148,163,184,0.45)'; ctx.lineWidth=1.5; ctx.setLineDash([5,4]);
  ctx.beginPath(); ctx.moveTo(b0[0],b0[1]); ctx.lineTo(b1[0],b1[1]); ctx.stroke();
  ctx.setLineDash([]);
  ctx.fillStyle='#94a3b8'; ctx.font='11px monospace'; ctx.fillText('+Z (beam)', b1[0]+6, b1[1]+4);

  // Vacuum target chamber wireframe (R=55 cm, y=+-30 cm)
  if(chk.chamber.checked){
    ctx.strokeStyle='rgba(148,163,184,0.28)'; ctx.lineWidth=1;
    for(const cy of [-30, 30]){
      ctx.beginPath();
      for(let k=0;k<=48;k++){
        const a=k*Math.PI*2/48, p=proj(55*Math.sin(a), cy, 55*Math.cos(a));
        if(k===0) ctx.moveTo(p[0],p[1]); else ctx.lineTo(p[0],p[1]);
      }
      ctx.stroke();
    }
    for(let k=0;k<12;k++){
      const a=k*Math.PI/6, p0=proj(55*Math.sin(a),-30,55*Math.cos(a)), p1=proj(55*Math.sin(a),30,55*Math.cos(a));
      ctx.beginPath(); ctx.moveTo(p0[0],p0[1]); ctx.lineTo(p1[0],p1[1]); ctx.stroke();
    }
  }

  // Collect visible front-facing 3D detector faces and painter-sort back-to-front
  const quads=[];
  for(const box of BOXES){
    if(!chk[box.group].checked) continue;
    const camV=box.verts.map(v=>toCam(v[0],v[1],v[2]));
    const scrV=camV.map(c=>projCam(c));
    for(const f of box.faces){
      const c0=camV[f.idx[0]], c1=camV[f.idx[1]], c2=camV[f.idx[2]], c3=camV[f.idx[3]];
      const fcx=(c0[0]+c1[0]+c2[0]+c3[0])*0.25;
      const fcy=(c0[1]+c1[1]+c2[1]+c3[1])*0.25;
      const fcz=(c0[2]+c1[2]+c2[2]+c3[2])*0.25;
      const nCam=toCam(f.n[0],f.n[1],f.n[2]);
      // Front-face test in exact perspective (camera sits at (0, 0, CAM_DIST) in cam space)
      const viewDot = nCam[0]*(-fcx) + nCam[1]*(-fcy) + nCam[2]*(CAM_DIST - fcz);
      if(viewDot <= 0) continue;
      const p0=scrV[f.idx[0]], p1=scrV[f.idx[1]], p2=scrV[f.idx[2]], p3=scrV[f.idx[3]];
      const shade=0.42 + 0.58*Math.max(0, dot(f.n, LIGHT));
      quads.push({pts:[p0,p1,p2,p3], z:fcz, rgb:box.rgb, edge:box.edge, alpha:box.alpha, shade});
    }
  }
  quads.sort((a,b)=>a.z-b.z);

  for(const q of quads){
    const r=Math.min(255,Math.round(q.rgb[0]*q.shade));
    const g=Math.min(255,Math.round(q.rgb[1]*q.shade));
    const b=Math.min(255,Math.round(q.rgb[2]*q.shade));
    ctx.fillStyle=`rgba(${r},${g},${b},${q.alpha})`;
    ctx.strokeStyle=q.edge;
    ctx.lineWidth=0.65;
    ctx.beginPath();
    ctx.moveTo(q.pts[0][0],q.pts[0][1]);
    ctx.lineTo(q.pts[1][0],q.pts[1][1]);
    ctx.lineTo(q.pts[2][0],q.pts[2][1]);
    ctx.lineTo(q.pts[3][0],q.pts[3][1]);
    ctx.closePath();
    ctx.fill();
    ctx.stroke();
  }

  // Target marker
  const t0=proj(0,0,0);
  ctx.fillStyle='#ef4444'; ctx.beginPath(); ctx.arc(t0[0],t0[1],4.5,0,6.28); ctx.fill();

  // Tracks
  if(chk.tracks.checked){
    for(const tr of TRACKS){
      ctx.strokeStyle=tr.pdg===2212?'#f87171':(tr.pdg===2112?'#60a5fa':(tr.pdg===22?'#fbbf24':'#cbd5e1'));
      ctx.lineWidth=1.6; ctx.beginPath();
      tr.pts.forEach((pt,i)=>{const p=proj(pt[0],pt[1],pt[2]); if(i===0) ctx.moveTo(p[0],p[1]); else ctx.lineTo(p[0],p[1]);});
      ctx.stroke();
    }
  }

  // Hits
  if(chk.hits.checked){
    for(const h of HITS){
      const p=proj(h[0],h[1],h[2]);
      ctx.fillStyle=h[3]===4?'#38bdf8':'#ef4444';
      ctx.beginPath(); ctx.arc(p[0],p[1],3.2,0,6.28); ctx.fill();
    }
  }
}
resize();
</script></body></html>
)JS";
  fh.close();

  fSim->Close();
  std::cout << "[OK] Exported VSCode visualization files in " << outDir << ":\n"
            << "     - " << sumRoot << "\n"
            << "     - " << pngFile << "\n"
            << "     - " << htmlFile << std::endl;
}
