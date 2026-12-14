// Analyze Gamma EMC single-photon benchmark:
//   3x5 CsI(Tl) (v2024, 10 cm ~ 5.4 X0) vs 4x4 LYSO (v2030_plus, 12 cm ~ 10.5 X0)
//
// Usage:
//   root -l -b -q 'macro/analyze_gamma_emc.C("build/gamma_emc")'

#include "TFile.h"
#include "TTree.h"
#include "TClonesArray.h"
#include "TH1F.h"
#include "TGraphErrors.h"
#include "TCanvas.h"
#include "TLegend.h"
#include "TStyle.h"
#include "TMath.h"
#include "TString.h"
#include <iostream>
#include <iomanip>
#include <vector>

struct GammaStat {
  Double_t eMeV;
  Double_t detEff;    // E_reco > 1 MeV [%]
  Double_t fepEff;    // E_reco > 0.85 * E_gamma [%]
  Double_t meanFrac;  // <E_reco> / E_gamma for detected events
  Double_t meanClSz;  // mean cluster size
};

static GammaStat EvalGammaReco(const TString& path, Double_t eMeV, TH1F* hSpec = nullptr) {
  GammaStat st{eMeV, 0, 0, 0, 0};
  TFile* f = TFile::Open(path.Data(), "READ");
  if (!f || f->IsZombie()) {
    std::cerr << "[WARN] Cannot open " << path << std::endl;
    return st;
  }
  TTree* t = static_cast<TTree*>(f->Get("cbmsim"));
  if (!t) { f->Close(); return st; }

  TClonesArray* gammas = nullptr;
  t->SetBranchAddress("CshineRecoGamma", &gammas);

  Long64_t nEnt = t->GetEntries();
  Int_t nDet = 0, nFep = 0;
  Double_t sumE = 0., sumCl = 0.;

  for (Long64_t ev = 0; ev < nEnt; ++ev) {
    t->GetEntry(ev);
    if (!gammas || gammas->GetEntriesFast() == 0) continue;
    CshineRecoGamma* rg = static_cast<CshineRecoGamma*>(gammas->At(0));
    if (!rg) continue;
    Double_t eReco = rg->GetEnergyMeV();
    if (hSpec) hSpec->Fill(eReco / eMeV);
    if (eReco > 1.0) {
      ++nDet;
      sumE  += eReco;
      sumCl += rg->GetClusterSize();
      if (eReco > 0.85 * eMeV) ++nFep;
    }
  }
  f->Close();

  if (nEnt > 0) {
    st.detEff = 100.0 * nDet / nEnt;
    st.fepEff = 100.0 * nFep / nEnt;
  }
  if (nDet > 0) {
    st.meanFrac = (sumE / nDet) / eMeV;
    st.meanClSz = sumCl / nDet;
  }
  return st;
}

void analyze_gamma_emc(TString inDir = "build/gamma_emc") {
  const std::vector<Double_t> energies = {5, 10, 20, 40, 60, 100};
  std::vector<GammaStat> csiStats, lysoStats;

  TH1F* hCsi20  = new TH1F("h_csi_20",  "", 110, 0.0, 1.15);
  TH1F* hLyso20 = new TH1F("h_lyso_20", "", 110, 0.0, 1.15);
  TH1F* hCsi60  = new TH1F("h_csi_60",  "", 110, 0.0, 1.15);
  TH1F* hLyso60 = new TH1F("h_lyso_60", "", 110, 0.0, 1.15);

  for (Double_t e : energies) {
    TH1F* hc = (e == 20) ? hCsi20  : ((e == 60) ? hCsi60  : nullptr);
    TH1F* hl = (e == 20) ? hLyso20 : ((e == 60) ? hLyso60 : nullptr);
    csiStats.push_back(EvalGammaReco(Form("%s/reco_csi_%.0fMeV.root",  inDir.Data(), e), e, hc));
    lysoStats.push_back(EvalGammaReco(Form("%s/reco_lyso_%.0fMeV.root", inDir.Data(), e), e, hl));
  }

  std::cout << "\n=================================================================================================\n";
  std::cout << "  CSHINEROOT Gamma EMC Benchmark: 3x5 CsI(Tl) [v2024, 10cm] vs 4x4 LYSO [CSHINE+, 12cm]\n";
  std::cout << "=================================================================================================\n";
  std::cout << std::left << std::setw(9) << "Eg[MeV]"
            << std::setw(14) << "CsI Det[%]"
            << std::setw(14) << "LYSO Det[%]"
            << std::setw(14) << "CsI >85%[%]"
            << std::setw(14) << "LYSO >85%[%]"
            << std::setw(14) << "CsI <E>/Eg"
            << std::setw(14) << "LYSO <E>/Eg"
            << "ClSz(CsI/LYSO)\n";
  std::cout << "-------------------------------------------------------------------------------------------------\n";
  std::cout << std::fixed << std::setprecision(2);
  for (size_t i = 0; i < energies.size(); ++i) {
    std::cout << std::setw(9)  << energies[i]
              << std::setw(14) << csiStats[i].detEff
              << std::setw(14) << lysoStats[i].detEff
              << std::setw(14) << csiStats[i].fepEff
              << std::setw(14) << lysoStats[i].fepEff
              << std::setw(14) << csiStats[i].meanFrac
              << std::setw(14) << lysoStats[i].meanFrac
              << Form("%.2f / %.2f", csiStats[i].meanClSz, lysoStats[i].meanClSz) << "\n";
  }
  std::cout << "=================================================================================================\n\n";

  // Draw side-by-side response spectra (left) and containment/efficiency curves (right)
  gStyle->SetOptStat(0);
  TCanvas* c = new TCanvas("c_gamma_emc", "Gamma EMC CsI vs LYSO Benchmark", 1320, 580);
  c->Divide(2, 1);

  c->cd(1);
  gPad->SetGrid();
  gPad->SetLeftMargin(0.12);
  gPad->SetRightMargin(0.04);
  if (hCsi20->Integral()  > 0) hCsi20->Scale(1.0  / hCsi20->Integral());
  if (hLyso20->Integral() > 0) hLyso20->Scale(1.0 / hLyso20->Integral());
  if (hCsi60->Integral()  > 0) hCsi60->Scale(1.0  / hCsi60->Integral());
  if (hLyso60->Integral() > 0) hLyso60->Scale(1.0 / hLyso60->Integral());

  hLyso20->SetTitle("Gamma EMC Cluster Response (E_{reco} / E_{#gamma});E_{reco} / E_{#gamma};Normalized Counts");
  hLyso20->SetLineColor(kBlue + 1);  hLyso20->SetLineWidth(2); hLyso20->SetLineStyle(1);
  hCsi20->SetLineColor(kBlue + 1);   hCsi20->SetLineWidth(2);  hCsi20->SetLineStyle(2);
  hLyso60->SetLineColor(kRed + 1);   hLyso60->SetLineWidth(2); hLyso60->SetLineStyle(1);
  hCsi60->SetLineColor(kRed + 1);    hCsi60->SetLineWidth(2);  hCsi60->SetLineStyle(2);

  Double_t yMax = TMath::Max(TMath::Max(hLyso20->GetMaximum(), hCsi20->GetMaximum()),
                             TMath::Max(hLyso60->GetMaximum(), hCsi60->GetMaximum())) * 1.18;
  hLyso20->SetMaximum(yMax);
  hLyso20->Draw("HIST");
  hCsi20->Draw("HIST SAME");
  hLyso60->Draw("HIST SAME");
  hCsi60->Draw("HIST SAME");

  TLegend* leg1 = new TLegend(0.15, 0.66, 0.62, 0.88);
  leg1->SetBorderSize(1); leg1->SetFillColor(kWhite);
  leg1->AddEntry(hLyso20, "4x4 LYSO (12 cm), 20 MeV", "l");
  leg1->AddEntry(hCsi20,  "3x5 CsI(Tl) (10 cm), 20 MeV", "l");
  leg1->AddEntry(hLyso60, "4x4 LYSO (12 cm), 60 MeV", "l");
  leg1->AddEntry(hCsi60,  "3x5 CsI(Tl) (10 cm), 60 MeV", "l");
  leg1->Draw();

  c->cd(2);
  gPad->SetGrid();
  gPad->SetLeftMargin(0.12);
  gPad->SetRightMargin(0.04);

  auto mkGr = [](const std::vector<GammaStat>& v, int mode, int col, int sty, int mk) {
    TGraphErrors* g = new TGraphErrors(v.size());
    for (size_t i = 0; i < v.size(); ++i) {
      Double_t y = (mode == 0) ? v[i].detEff : v[i].fepEff;
      g->SetPoint(i, v[i].eMeV, y);
      g->SetPointError(i, 0., 0.);
    }
    g->SetLineColor(col); g->SetMarkerColor(col);
    g->SetLineStyle(sty); g->SetLineWidth(2);
    g->SetMarkerStyle(mk); g->SetMarkerSize(1.1);
    return g;
  };

  TGraphErrors* gLysoDet = mkGr(lysoStats, 0, kBlue + 1, 1, 20);
  TGraphErrors* gCsiDet  = mkGr(csiStats,  0, kBlue + 1, 2, 24);
  TGraphErrors* gLysoFep = mkGr(lysoStats, 1, kRed + 1,  1, 21);
  TGraphErrors* gCsiFep  = mkGr(csiStats,  1, kRed + 1,  2, 25);

  gLysoDet->SetTitle("Gamma EMC Efficiency vs Energy;Photon Energy E_{#gamma} [MeV];Efficiency [%]");
  gLysoDet->GetXaxis()->SetLimits(0.0, 105.0);
  gLysoDet->SetMinimum(0.0);
  gLysoDet->SetMaximum(105.0);
  gLysoDet->Draw("APL");
  gCsiDet->Draw("PL SAME");
  gLysoFep->Draw("PL SAME");
  gCsiFep->Draw("PL SAME");

  TLegend* leg2 = new TLegend(0.42, 0.16, 0.94, 0.40);
  leg2->SetBorderSize(1); leg2->SetFillColor(kWhite);
  leg2->AddEntry(gLysoDet, "LYSO (12 cm): Det Eff (E > 1 MeV)", "lp");
  leg2->AddEntry(gCsiDet,  "CsI(Tl) (10 cm): Det Eff (E > 1 MeV)", "lp");
  leg2->AddEntry(gLysoFep, "LYSO (12 cm): Peak Eff (E > 0.85 E_{#gamma})", "lp");
  leg2->AddEntry(gCsiFep,  "CsI(Tl) (10 cm): Peak Eff (E > 0.85 E_{#gamma})", "lp");
  leg2->Draw();

  TString pngOut  = Form("%s/gamma_emc_csi_vs_lyso.png",  inDir.Data());
  TString rootOut = Form("%s/gamma_emc_csi_vs_lyso.root", inDir.Data());
  c->SaveAs(pngOut.Data());
  TFile* fout = TFile::Open(rootOut.Data(), "RECREATE");
  c->Write();
  fout->Close();
  std::cout << "[OK] Saved Gamma EMC plot -> " << pngOut << " and " << rootOut << std::endl;
}
