// Analyze reconstructed SSDT tracks for p, d, t, 3He, alpha from build/ssd_pid.
// Plots side-by-side L1-L2 and L2-CsI DeltaE-E PID banana plots and prints
// per-species reconstruction efficiency and angular resolution.
//
// Usage:
//   root -l -b -q 'macro/analyze_ssd_pid.C("build/ssd_pid")'

#include "TFile.h"
#include "TTree.h"
#include "TClonesArray.h"
#include "TGraph.h"
#include "TCanvas.h"
#include "TLegend.h"
#include "TH2F.h"
#include "TStyle.h"
#include "TMath.h"
#include "TString.h"
#include <iostream>
#include <iomanip>
#include <vector>

struct SpeciesSpec {
  const char* tag;
  const char* label;
  int color;
};

void analyze_ssd_pid(TString inDir = "build/ssd_pid") {
  const std::vector<SpeciesSpec> specs = {
    {"p",   "p",       kBlue + 1},
    {"d",   "d",       kCyan + 2},
    {"t",   "t",       kGreen + 2},
    {"he3", "^{3}He",  kOrange + 7},
    {"a",   "#alpha",  kRed + 1}
  };

  std::vector<TGraph*> gL1L2, gL2CsI;

  std::cout << "\n=====================================================================================\n";
  std::cout << "  CSHINEROOT SSDT Single-Particle PID Benchmark (SSDT #0, E/A = 8..60 MeV/u)\n";
  std::cout << "=====================================================================================\n";
  std::cout << std::left << std::setw(8) << "Ion"
            << std::setw(10) << "N_ev"
            << std::setw(14) << "RecoEff[%]"
            << std::setw(14) << "L1-L2 stop"
            << std::setw(14) << "L2-CsI hit"
            << std::setw(13) << "sigTheta[deg]"
            << "sigPhi[deg]\n";
  std::cout << "-------------------------------------------------------------------------------------\n";
  std::cout << std::fixed << std::setprecision(2);

  for (const auto& sp : specs) {
    TString simPath  = Form("%s/sim_%s.root",  inDir.Data(), sp.tag);
    TString recoPath = Form("%s/reco_%s.root", inDir.Data(), sp.tag);

    TFile* fSim  = TFile::Open(simPath.Data(),  "READ");
    TFile* fReco = TFile::Open(recoPath.Data(), "READ");
    TGraph* gr12 = new TGraph();
    TGraph* gr23 = new TGraph();
    gr12->SetMarkerColor(sp.color); gr12->SetMarkerStyle(6);
    gr23->SetMarkerColor(sp.color); gr23->SetMarkerStyle(6);

    if (!fSim || fSim->IsZombie() || !fReco || fReco->IsZombie()) {
      std::cerr << "[WARN] Missing sim/reco for " << sp.tag << std::endl;
      gL1L2.push_back(gr12);
      gL2CsI.push_back(gr23);
      continue;
    }

    TTree* tSim  = static_cast<TTree*>(fSim->Get("cbmsim"));
    TTree* tReco = static_cast<TTree*>(fReco->Get("cbmsim"));
    TClonesArray* mcTracks   = nullptr;
    TClonesArray* recoTracks = nullptr;
    tSim->SetBranchAddress("MCTrack", &mcTracks);
    tReco->SetBranchAddress("CshineRecoTrack", &recoTracks);

    Long64_t nEnt = TMath::Min(tSim->GetEntries(), tReco->GetEntries());
    Int_t nReco = 0, nStopL2 = 0, nHitCsI = 0;
    Double_t sumDTh = 0., sumDTh2 = 0., sumDPh = 0., sumDPh2 = 0.;
    Int_t nAng = 0;

    for (Long64_t ev = 0; ev < nEnt; ++ev) {
      tSim->GetEntry(ev);
      tReco->GetEntry(ev);
      if (!recoTracks || recoTracks->GetEntriesFast() == 0) continue;

      Double_t trueTh = -999., truePh = -999.;
      if (mcTracks && mcTracks->GetEntriesFast() > 0) {
        CshineMCTrack* tr = static_cast<CshineMCTrack*>(mcTracks->At(0));
        if (tr) {
          TVector3 p(tr->GetPx(), tr->GetPy(), tr->GetPz());
          trueTh = p.Theta() * TMath::RadToDeg();
          truePh = p.Phi() * TMath::RadToDeg();
        }
      }

      CshineRecoTrack* rt = static_cast<CshineRecoTrack*>(recoTracks->At(0));
      if (!rt) continue;
      ++nReco;

      Double_t e1 = rt->GetEL1MeV();
      Double_t e2 = rt->GetEL2MeV();
      Double_t e3 = rt->GetECsiMeV();

      if (e1 > 0.2 && e2 > 0.2 && e3 < 0.5) {
        gr12->SetPoint(gr12->GetN(), e2, e1);
        ++nStopL2;
      } else if (e2 > 0.2 && e3 >= 0.5) {
        gr23->SetPoint(gr23->GetN(), e3, e2);
        ++nHitCsI;
      }

      if (trueTh > -900. && rt->GetThetaDeg() > -900.) {
        Double_t dth = rt->GetThetaDeg() - trueTh;
        Double_t dph = rt->GetPhiDeg() - truePh;
        while (dph >  180.) dph -= 360.;
        while (dph < -180.) dph += 360.;
        sumDTh  += dth; sumDTh2 += dth * dth;
        sumDPh  += dph; sumDPh2 += dph * dph;
        ++nAng;
      }
    }

    Double_t eff = (nEnt > 0) ? (100.0 * nReco / nEnt) : 0.0;
    Double_t sigTh = (nAng > 1) ? TMath::Sqrt(TMath::Max(0., sumDTh2 / nAng - (sumDTh / nAng) * (sumDTh / nAng))) : 0.0;
    Double_t sigPh = (nAng > 1) ? TMath::Sqrt(TMath::Max(0., sumDPh2 / nAng - (sumDPh / nAng) * (sumDPh / nAng))) : 0.0;

    std::cout << std::setw(8)  << sp.tag
              << std::setw(10) << nEnt
              << std::setw(14) << eff
              << std::setw(14) << nStopL2
              << std::setw(14) << nHitCsI
              << std::setw(13) << sigTh
              << sigPh << "\n";

    gL1L2.push_back(gr12);
    gL2CsI.push_back(gr23);
    fSim->Close();
    fReco->Close();
  }
  std::cout << "=====================================================================================\n\n";

  // Draw side-by-side DeltaE-E PID plots
  gStyle->SetOptStat(0);
  TCanvas* c = new TCanvas("c_ssdpid", "SSDT DeltaE-E PID Benchmark", 1300, 580);
  c->Divide(2, 1);

  c->cd(1);
  gPad->SetGrid();
  gPad->SetLeftMargin(0.12);
  gPad->SetRightMargin(0.04);
  TH2F* h1 = new TH2F("h_l1l2", "SSDT L1-L2 #DeltaE-E (Stopped in L2);L2 DSSD Energy [MeV];L1 Si #DeltaE [MeV]",
                      100, 0., 65., 100, 0., 35.);
  h1->Draw();
  for (auto* gr : gL1L2) if (gr->GetN() > 0) gr->Draw("P SAME");
  TLegend* leg1 = new TLegend(0.72, 0.62, 0.94, 0.88);
  leg1->SetBorderSize(1); leg1->SetFillColor(kWhite);
  for (size_t i = 0; i < specs.size(); ++i) {
    TGraph* dummy = new TGraph();
    dummy->SetMarkerColor(specs[i].color); dummy->SetMarkerStyle(20); dummy->SetMarkerSize(1.0);
    leg1->AddEntry(dummy, specs[i].label, "p");
  }
  leg1->Draw();

  c->cd(2);
  gPad->SetGrid();
  gPad->SetLeftMargin(0.12);
  gPad->SetRightMargin(0.04);
  TH2F* h2 = new TH2F("h_l2csi", "SSDT L2-CsI #DeltaE-E (Punch-through to CsI);CsI(Tl) Quenched Light [MeVee];L2 DSSD #DeltaE [MeV]",
                      100, 0., 220., 100, 0., 55.);
  h2->Draw();
  for (auto* gr : gL2CsI) if (gr->GetN() > 0) gr->Draw("P SAME");
  leg1->Draw();

  TString pngOut  = Form("%s/ssd_pid_banana.png",  inDir.Data());
  TString rootOut = Form("%s/ssd_pid_banana.root", inDir.Data());
  c->SaveAs(pngOut.Data());
  TFile* fout = TFile::Open(rootOut.Data(), "RECREATE");
  c->Write();
  fout->Close();
  std::cout << "[OK] Saved PID plot -> " << pngOut << " and " << rootOut << std::endl;
}
