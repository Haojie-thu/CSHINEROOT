// Analyze single-neutron efficiency simulations produced by run_neutron_eff_sim.C.
// Compares Wall 0 (15x15x15 cm^3, 2024 spec) vs Wall 1 (15x15x10 cm^3, new CSHINE+ spec)
// across light thresholds (0.10, 0.25, 0.50 MeVee) and computes multi-unit crosstalk rate.
//
// Usage:
//   root -l -b -q 'macro/analyze_neutron_eff.C("build/n_eff")'

#include "TFile.h"
#include "TTree.h"
#include "TClonesArray.h"
#include "TGraphErrors.h"
#include "TCanvas.h"
#include "TLegend.h"
#include "TAxis.h"
#include "TStyle.h"
#include "TMath.h"
#include "TString.h"
#include <iostream>
#include <iomanip>
#include <map>
#include <vector>

struct EffPoint {
  Double_t eMeV;
  Int_t    nEvents;
  Double_t eff010, err010;
  Double_t eff025, err025;
  Double_t eff050, err050;
  Double_t xtalk010; // fraction of detected events (L>=0.1 MeVee) with >=2 fired units
};

static EffPoint EvalSimFile(const TString& path, Double_t eMeV, Int_t targetWall) {
  EffPoint res{eMeV, 0, 0, 0, 0, 0, 0, 0, 0};
  TFile* f = TFile::Open(path.Data(), "READ");
  if (!f || f->IsZombie()) {
    std::cerr << "[WARN] Cannot open " << path << std::endl;
    return res;
  }
  TTree* t = static_cast<TTree*>(f->Get("cbmsim"));
  if (!t) { f->Close(); return res; }

  TClonesArray* pts = nullptr;
  t->SetBranchAddress("CshineNeutronPoint", &pts);

  Long64_t nEnt = t->GetEntries();
  res.nEvents = static_cast<Int_t>(nEnt);
  Int_t n010 = 0, n025 = 0, n050 = 0, nXtalk = 0;

  for (Long64_t ev = 0; ev < nEnt; ++ev) {
    t->GetEntry(ev);
    if (!pts) continue;

    // Sum Birks-quenched light yield [MeVee] per unit inside the target wall
    std::map<Int_t, Double_t> unitLight;
    for (Int_t i = 0; i < pts->GetEntriesFast(); ++i) {
      CshineNeutronPoint* p = static_cast<CshineNeutronPoint*>(pts->At(i));
      if (!p || p->GetWallID() != targetWall) continue;
      unitLight[p->GetUnitID()] += p->GetLightYield();
    }

    Int_t nFired010 = 0;
    Double_t maxLight = 0.0;
    for (const auto& kv : unitLight) {
      if (kv.second > maxLight) maxLight = kv.second;
      if (kv.second >= 0.10) ++nFired010;
    }

    if (maxLight >= 0.10) {
      ++n010;
      if (nFired010 >= 2) ++nXtalk;
    }
    if (maxLight >= 0.25) ++n025;
    if (maxLight >= 0.50) ++n050;
  }

  f->Close();
  if (nEnt > 0) {
    Double_t N = static_cast<Double_t>(nEnt);
    res.eff010 = 100.0 * n010 / N;
    res.eff025 = 100.0 * n025 / N;
    res.eff050 = 100.0 * n050 / N;
    res.err010 = 100.0 * TMath::Sqrt((n010 / N) * (1.0 - n010 / N) / N);
    res.err025 = 100.0 * TMath::Sqrt((n025 / N) * (1.0 - n025 / N) / N);
    res.err050 = 100.0 * TMath::Sqrt((n050 / N) * (1.0 - n050 / N) / N);
    res.xtalk010 = (n010 > 0) ? (100.0 * nXtalk / n010) : 0.0;
  }
  return res;
}

void analyze_neutron_eff(TString inDir = "build/n_eff") {
  const std::vector<Double_t> energies = {2, 5, 10, 15, 20, 30, 50, 80, 100};
  std::vector<EffPoint> w15, w10;

  for (Double_t e : energies) {
    w15.push_back(EvalSimFile(Form("%s/sim_w0_%.0fMeV.root", inDir.Data(), e), e, 0));
    w10.push_back(EvalSimFile(Form("%s/sim_w1_%.0fMeV.root", inDir.Data(), e), e, 1));
  }

  std::cout << "\n=================================================================================================\n";
  std::cout << "  CSHINEROOT Single-Neutron Intrinsic Efficiency: 15 cm Wall (2024) vs 10 cm Wall (CSHINE+ 2027)\n";
  std::cout << "=================================================================================================\n";
  std::cout << std::left << std::setw(8) << "En[MeV]"
            << std::setw(14) << "15cm(0.1)"
            << std::setw(14) << "10cm(0.1)"
            << std::setw(14) << "15cm(0.25)"
            << std::setw(14) << "10cm(0.25)"
            << std::setw(14) << "15cm(0.5)"
            << std::setw(14) << "10cm(0.5)"
            << "Xtalk15/10[%]\n";
  std::cout << "-------------------------------------------------------------------------------------------------\n";
  std::cout << std::fixed << std::setprecision(2);
  for (size_t i = 0; i < energies.size(); ++i) {
    std::cout << std::setw(8) << energies[i]
              << std::setw(14) << Form("%.2f +- %.2f", w15[i].eff010, w15[i].err010)
              << std::setw(14) << Form("%.2f +- %.2f", w10[i].eff010, w10[i].err010)
              << std::setw(14) << Form("%.2f +- %.2f", w15[i].eff025, w15[i].err025)
              << std::setw(14) << Form("%.2f +- %.2f", w10[i].eff025, w10[i].err025)
              << std::setw(14) << Form("%.2f +- %.2f", w15[i].eff050, w15[i].err050)
              << std::setw(14) << Form("%.2f +- %.2f", w10[i].eff050, w10[i].err050)
              << Form("%.1f / %.1f", w15[i].xtalk010, w10[i].xtalk010) << "\n";
  }
  std::cout << "=================================================================================================\n\n";

  // Build comparison plot
  gStyle->SetOptStat(0);
  TCanvas* c = new TCanvas("c_neff", "Neutron Efficiency 15cm vs 10cm", 900, 620);
  c->SetGrid();
  c->SetLeftMargin(0.11);
  c->SetRightMargin(0.04);
  c->SetTopMargin(0.08);
  c->SetBottomMargin(0.12);

  auto makeGraph = [](const std::vector<EffPoint>& pts, int thrIdx, int color, int style, int marker) {
    TGraphErrors* g = new TGraphErrors(pts.size());
    for (size_t i = 0; i < pts.size(); ++i) {
      Double_t y = (thrIdx == 0) ? pts[i].eff010 : (thrIdx == 1 ? pts[i].eff025 : pts[i].eff050);
      Double_t e = (thrIdx == 0) ? pts[i].err010 : (thrIdx == 1 ? pts[i].err025 : pts[i].err050);
      g->SetPoint(i, pts[i].eMeV, y);
      g->SetPointError(i, 0.0, e);
    }
    g->SetLineColor(color);
    g->SetMarkerColor(color);
    g->SetLineStyle(style);
    g->SetLineWidth(2);
    g->SetMarkerStyle(marker);
    g->SetMarkerSize(1.1);
    return g;
  };

  TGraphErrors* g15_010 = makeGraph(w15, 0, kBlue + 1,   1, 20);
  TGraphErrors* g10_010 = makeGraph(w10, 0, kBlue + 1,   2, 24);
  TGraphErrors* g15_025 = makeGraph(w15, 1, kGreen + 2,  1, 21);
  TGraphErrors* g10_025 = makeGraph(w10, 1, kGreen + 2,  2, 25);
  TGraphErrors* g15_050 = makeGraph(w15, 2, kRed + 1,    1, 22);
  TGraphErrors* g10_050 = makeGraph(w10, 2, kRed + 1,    2, 26);

  g15_010->SetTitle("CSHINEROOT Neutron Intrinsic Efficiency: 15 cm (2024) vs 10 cm (CSHINE+);Neutron Kinetic Energy E_{n} [MeV];Intrinsic Detection Efficiency [%]");
  g15_010->GetXaxis()->SetLimits(0.0, 105.0);
  g15_010->SetMinimum(0.0);
  g15_010->SetMaximum(95.0);
  g15_010->Draw("APL");
  g10_010->Draw("PL SAME");
  g15_025->Draw("PL SAME");
  g10_025->Draw("PL SAME");
  g15_050->Draw("PL SAME");
  g10_050->Draw("PL SAME");

  TLegend* leg = new TLegend(0.54, 0.62, 0.94, 0.89);
  leg->SetBorderSize(1);
  leg->SetFillColor(kWhite);
  leg->AddEntry(g15_010, "15 cm wall (2024), thr = 0.10 MeVee", "lp");
  leg->AddEntry(g10_010, "10 cm wall (2027), thr = 0.10 MeVee", "lp");
  leg->AddEntry(g15_025, "15 cm wall (2024), thr = 0.25 MeVee", "lp");
  leg->AddEntry(g10_025, "10 cm wall (2027), thr = 0.25 MeVee", "lp");
  leg->AddEntry(g15_050, "15 cm wall (2024), thr = 0.50 MeVee", "lp");
  leg->AddEntry(g10_050, "10 cm wall (2027), thr = 0.50 MeVee", "lp");
  leg->Draw();

  TString pngOut = Form("%s/neutron_eff_15vs10cm.png", inDir.Data());
  TString rootOut = Form("%s/neutron_eff_15vs10cm.root", inDir.Data());
  c->SaveAs(pngOut.Data());
  TFile* fout = TFile::Open(rootOut.Data(), "RECREATE");
  c->Write();
  g15_010->Write("g15_010"); g10_010->Write("g10_010");
  g15_025->Write("g15_025"); g10_025->Write("g10_025");
  g15_050->Write("g15_050"); g10_050->Write("g10_050");
  fout->Close();
  std::cout << "[OK] Saved plot -> " << pngOut << " and " << rootOut << std::endl;
}
