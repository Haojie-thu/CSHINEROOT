// Export VSCode-friendly visualization artifacts from a CSHINEROOT simulation file:
//   1) <outDir>/cshine_vis_summary.root : FAIRGeom + energy/light/hit histograms (for VSCode ROOT Viewer)
//   2) <outDir>/cshine_layout_hits.png  : 4-panel static overview (XZ top, XY front, hit spectrum, hit map)
//   3) <outDir>/cshine_vis_3d.html      : standalone interactive 3D HTML viewer (detector layout + tracks + hits)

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
#include "TVirtualGeoTrack.h"
#include "TMath.h"
#include "TSystem.h"
#include <fstream>
#include <vector>
#include <iostream>


struct Hit3D { double x, y, z, val; int det; }; // det: 1=SSD, 2=Gamma, 3=Neutron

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
  TClonesArray* geoTrks = nullptr;
  if (tree->GetBranch("CshineSsdPoint"))     tree->SetBranchAddress("CshineSsdPoint",     &ssdPts);
  if (tree->GetBranch("CshineGammaPoint"))   tree->SetBranchAddress("CshineGammaPoint",   &gamPts);
  if (tree->GetBranch("CshineNeutronPoint")) tree->SetBranchAddress("CshineNeutronPoint", &neuPts);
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
        hGamE->Fill(e);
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
    if (geoTrks && tracks.size() < 60) {
      for (Int_t i = 0; i < geoTrks->GetEntriesFast() && tracks.size() < 60; ++i) {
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
  // Embed full TGeoManager (FAIRGeom) into cshine_vis_summary.root so VSCode ROOT Viewer shows 3D geometry directly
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
  if (!geomToSave) {
    TFile* fPar = TFile::Open(parFile, "READ");
    if (fPar && !fPar->IsZombie()) {
      TObject* obj = fPar->Get("FAIRGeom");
      if (obj) {
        fOut->cd();
        obj->Write("FAIRGeom");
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
  TH2D* frameXZ = new TH2D("frameXZ", "CSHINE+ Top View (Z-X) with Tracks & Hits;Z (cm);X (cm)", 10, -150, 150, 10, -150, 150);
  frameXZ->SetStats(0);
  frameXZ->Draw();

  // Draw vacuum target chamber outline (R=55 cm) in XZ top view
  TPolyLine* chRing = new TPolyLine();
  for (int k = 0; k <= 72; ++k) {
    double a = k * TMath::TwoPi() / 72.0;
    chRing->SetNextPoint(55.0 * TMath::Cos(a), 55.0 * TMath::Sin(a));
  }
  chRing->SetLineColor(kGray + 1);
  chRing->SetLineStyle(2);
  chRing->SetLineWidth(1);
  chRing->Draw("SAME");

  // Draw SSDT positions (R=35.5)
  const double ssdAz[6] = {34, 58, 82, -34, -58, -82};
  TGraph* gSsdPos = new TGraph();
  for (int i = 0; i < 6; ++i) {
    double a = ssdAz[i] * TMath::DegToRad();
    gSsdPos->SetPoint(i, 35.5 * TMath::Cos(a), 35.5 * TMath::Sin(a));
  }
  gSsdPos->SetMarkerStyle(21); gSsdPos->SetMarkerColor(kPink + 1); gSsdPos->SetMarkerSize(1.3);
  gSsdPos->Draw("P SAME");

  // Draw Neutron wall positions (3 walls x 5 cols, R=114)
  const double wallAz[3] = {38, -38, -96};
  TGraph* gNeuPos = new TGraph();
  int npIdx = 0;
  for (int w = 0; w < 3; ++w) {
    for (int col = -2; col <= 2; ++col) {
      double a = (wallAz[w] + col * 10.5) * TMath::DegToRad();
      gNeuPos->SetPoint(npIdx++, 114.0 * TMath::Cos(a), 114.0 * TMath::Sin(a));
    }
  }
  gNeuPos->SetMarkerStyle(21); gNeuPos->SetMarkerColor(kGreen + 2); gNeuPos->SetMarkerSize(1.5);
  gNeuPos->Draw("P SAME");

  // Draw Gamma EMC (az=108, R=106)
  TGraph* gGamPos = new TGraph(1);
  gGamPos->SetPoint(0, 106.0 * TMath::Cos(108.0 * TMath::DegToRad()), 106.0 * TMath::Sin(108.0 * TMath::DegToRad()));
  gGamPos->SetMarkerStyle(21); gGamPos->SetMarkerColor(kOrange + 1); gGamPos->SetMarkerSize(1.8);
  gGamPos->Draw("P SAME");

  // Draw simulated tracks in XZ
  for (size_t i = 0; i < tracks.size(); ++i) {
    TPolyLine* pl = new TPolyLine();
    for (const auto& pt : tracks[i]) pl->SetNextPoint(pt[2], pt[0]);
    int pdg = trackPdgs[i];
    pl->SetLineColor(pdg == 2212 ? kRed : (pdg == 2112 ? kBlue : (pdg == 22 ? kOrange + 7 : kGray + 2)));
    pl->SetLineWidth(1);
    pl->Draw("SAME");
  }

  // Draw hit points in XZ
  TGraph* gHitsXZ = new TGraph();
  for (size_t i = 0; i < hits.size(); ++i) gHitsXZ->SetPoint(i, hits[i].z, hits[i].x);
  if (gHitsXZ->GetN() > 0) {
    gHitsXZ->SetMarkerStyle(20); gHitsXZ->SetMarkerColor(kRed + 1); gHitsXZ->SetMarkerSize(0.7);
    gHitsXZ->Draw("P SAME");
  }

  TLegend* leg = new TLegend(0.12, 0.68, 0.48, 0.89);
  leg->AddEntry(chRing,  "Vac Chamber (R=55 cm)", "l");
  leg->AddEntry(gSsdPos, "12 SSDT (R=35.5 cm)", "p");
  leg->AddEntry(gNeuPos, "60 Neutron (R=114 cm)", "p");
  leg->AddEntry(gGamPos, "4x4 Gamma (R=106 cm)", "p");
  leg->AddEntry(gHitsXZ, "MC Hit Points", "p");
  leg->Draw();

  // Panel 2: XY Front View
  c->cd(2);
  gPad->SetGrid();
  TH2D* frameXY = new TH2D("frameXY", "CSHINE+ Front View (X-Y) with Tracks & Hits;X (cm);Y (cm)", 10, -150, 150, 10, -90, 90);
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

  // ---- 3. Export standalone interactive 3D HTML viewer (pure Canvas3D, zero CDN needed) ----
  TString htmlFile = Form("%s/cshine_vis_3d.html", outDir.Data());
  std::ofstream fh(htmlFile.Data());
  fh << "<!DOCTYPE html><html lang='zh-CN'><head><meta charset='utf-8'>"
     << "<title>CSHINEROOT Interactive 3D Event Display</title>"
     << "<style>body{margin:0;background:#0f172a;color:#e2e8f0;font-family:system-ui,sans-serif;overflow:hidden}"
     << "#hud{position:fixed;top:12px;left:12px;background:rgba(15,23,42,.85);padding:10px 14px;border:1px solid #334155;border-radius:8px;font-size:13px;line-height:1.5}"
     << "canvas{display:block;width:100vw;height:100vh;cursor:grab}</style></head><body>"
     << "<div id='hud'><b>CSHINE+ Interactive 3D Viewer</b><br>"
     << "Drag to rotate · Scroll to zoom · Double-click to reset<br>"
     << "<span style='color:#94a3b8'>○ Vac Chamber (R=55 cm)</span> · "
     << "<span style='color:#f472b6'>■ SSDT (12)</span> · "
     << "<span style='color:#fb923c'>■ Gamma EMC (4x4)</span> · "
     << "<span style='color:#34d399'>■ Neutron (3x20)</span><br>"
     << "<span style='color:#ef4444'>● Hits (" << hits.size() << ")</span> · "
     << "Tracks (" << tracks.size() << "): "
     << "<span style='color:#f87171'>— p</span> "
     << "<span style='color:#60a5fa'>— n</span> "
     << "<span style='color:#fbbf24'>— γ</span> "
     << "<span style='color:#94a3b8'>— ion/other</span><br>"
     << "<label><input id='chkChamber' type='checkbox' checked> Chamber</label> "
     << "<label><input id='chkTracks' type='checkbox' checked> Tracks</label> "
     << "<label><input id='chkHits' type='checkbox' checked> Hits</label></div>"
     << "<canvas id='cv'></canvas><script>\n";

  // Embed hits JSON
  fh << "const HITS=[";
  for (size_t i = 0; i < hits.size(); ++i) {
    if (i) fh << ",";
    fh << "[" << hits[i].x << "," << hits[i].y << "," << hits[i].z << "," << hits[i].det << "]";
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
let W,H,yaw=-0.55,pitch=0.45,zoom=2.4,drag=false,lx=0,ly=0;
function resize(){W=cv.width=window.innerWidth;H=cv.height=window.innerHeight;draw();}
window.onresize=resize;
cv.onmousedown=e=>{drag=true;lx=e.clientX;ly=e.clientY;};
window.onmouseup=()=>drag=false;
window.onmousemove=e=>{if(!drag)return;yaw+=(e.clientX-lx)*0.008;pitch=Math.max(-1.4,Math.min(1.4,pitch+(e.clientY-ly)*0.008));lx=e.clientX;ly=e.clientY;draw();};
cv.onwheel=e=>{e.preventDefault();zoom*=e.deltaY>0?0.92:1.08;zoom=Math.max(0.5,Math.min(10,zoom));draw();};
cv.ondblclick=()=>{yaw=-0.55;pitch=0.45;zoom=2.4;draw();};

const DETS=[];
// 12 SSDT
for(const az of [34,58,82,-34,-58,-82])for(const el of [-13,18]){
  const a=az*Math.PI/180,e=el*Math.PI/180,R=35.5;
  DETS.push({x:R*Math.cos(e)*Math.sin(a),y:R*Math.sin(e),z:R*Math.cos(e)*Math.cos(a),r:4.5,col:'#f472b6'});
}
// 60 Neutron
for(const wc of [38,-38,-96])for(let c=-2;c<=2;c++)for(const y of [-25.5,-8.5,8.5,25.5]){
  const a=(wc+c*10.5)*Math.PI/180,R=114;
  DETS.push({x:R*Math.sin(a),y:y,z:R*Math.cos(a),r:7.5,col:'#34d399'});
}
// Gamma EMC
{const a=108*Math.PI/180,R=106;DETS.push({x:R*Math.sin(a),y:-16.5,z:R*Math.cos(a),r:10,col:'#fb923c'});}

const chkChamber=document.getElementById('chkChamber'),chkTracks=document.getElementById('chkTracks'),chkHits=document.getElementById('chkHits');
chkChamber.onchange=chkTracks.onchange=chkHits.onchange=draw;

function proj(x,y,z){
  const cy=Math.cos(yaw),sy=Math.sin(yaw),cp=Math.cos(pitch),sp=Math.sin(pitch);
  const x1=x*cy-z*sy, z1=x*sy+z*cy;
  const y2=y*cp-z1*sp, z2=y*sp+z1*cp;
  const s=zoom*380/(420+z2);
  return [W/2+x1*s, H/2-y2*s, z2, s];
}
function draw(){
  ctx.fillStyle='#0f172a';ctx.fillRect(0,0,W,H);
  // Beam axis (+Z)
  const b0=proj(0,0,-120),b1=proj(0,0,140);
  ctx.strokeStyle='#475569';ctx.lineWidth=1.5;ctx.beginPath();ctx.moveTo(b0[0],b0[1]);ctx.lineTo(b1[0],b1[1]);ctx.stroke();
  // Vacuum target chamber wireframe (R=55 cm, y=+-30 cm)
  if(chkChamber.checked){
    ctx.strokeStyle='rgba(148,163,184,0.35)';ctx.lineWidth=1;
    for(const cy of [-30, 30]){
      ctx.beginPath();
      for(let k=0;k<=48;k++){
        const a=k*Math.PI*2/48, p=proj(55*Math.sin(a), cy, 55*Math.cos(a));
        if(k===0) ctx.moveTo(p[0],p[1]); else ctx.lineTo(p[0],p[1]);
      }
      ctx.stroke();
    }
    for(let k=0;k<8;k++){
      const a=k*Math.PI/4, p0=proj(55*Math.sin(a),-30,55*Math.cos(a)), p1=proj(55*Math.sin(a),30,55*Math.cos(a));
      ctx.beginPath();ctx.moveTo(p0[0],p0[1]);ctx.lineTo(p1[0],p1[1]);ctx.stroke();
    }
  }
  // Target
  const t0=proj(0,0,0);ctx.fillStyle='#ef4444';ctx.beginPath();ctx.arc(t0[0],t0[1],4,0,6.28);ctx.fill();
  // Detectors sorted by depth
  const dlist=DETS.map(d=>{const p=proj(d.x,d.y,d.z);return{...d,px:p[0],py:p[1],pz:p[2],ps:p[3]};}).sort((a,b)=>b.pz-a.pz);
  for(const d of dlist){
    const sz=Math.max(3,d.r*d.ps);
    ctx.fillStyle=d.col+'55';ctx.strokeStyle=d.col;ctx.lineWidth=1;
    ctx.fillRect(d.px-sz/2,d.py-sz/2,sz,sz);ctx.strokeRect(d.px-sz/2,d.py-sz/2,sz,sz);
  }
  // Tracks
  if(chkTracks.checked){
    for(const tr of TRACKS){
      ctx.strokeStyle=tr.pdg===2212?'#f87171':(tr.pdg===2112?'#60a5fa':(tr.pdg===22?'#fbbf24':'#94a3b8'));
      ctx.lineWidth=1.5;ctx.beginPath();
      tr.pts.forEach((pt,i)=>{const p=proj(pt[0],pt[1],pt[2]);if(i===0)ctx.moveTo(p[0],p[1]);else ctx.lineTo(p[0],p[1]);});
      ctx.stroke();
    }
  }
  // Hits
  if(chkHits.checked){
    for(const h of HITS){
      const p=proj(h[0],h[1],h[2]);
      ctx.fillStyle='#ef4444';ctx.beginPath();ctx.arc(p[0],p[1],3,0,6.28);ctx.fill();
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
