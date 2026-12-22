// Plot Neutron Array & SSD energy spectra and (y, pT) phase-space distributions
// from CshineReco output (ImQMD+GEMINI Sn124+Sn124 @ 25 MeV/u).
#include "TFile.h"
#include "TTree.h"
#include "TClonesArray.h"
#include "TH1D.h"
#include "TH2D.h"
#include "TCanvas.h"
#include "TStyle.h"
#include "TMath.h"
#include "TVector3.h"
#include "TLine.h"
#include <iostream>

namespace {
constexpr Double_t kProtonMassMeV  = 938.272088;
constexpr Double_t kNeutronMassMeV = 939.565420;

TVector3 GetNeutronUnitDir(Int_t wallID, Int_t unitID) {
  // Exact NIMA 1070 Table 2 (Wall 0: beam-RIGHT, Wall 1: mirrored beam-LEFT) + Wall 2 (wing -58..-82 deg)
  static const Double_t kTbl2R[4][5] = {
    {220.5, 220.7, 220.7, 220.7, 220.5},
    {221.1, 221.4, 221.4, 221.4, 221.2},
    {221.7, 221.9, 222.0, 221.9, 221.7},
    {222.1, 222.3, 222.4, 222.3, 222.1}
  };
  static const Double_t kTbl2Th[4][5] = {
    {30., 35., 41., 46., 52.},
    {29., 34., 40., 46., 51.},
    {29., 35., 40., 46., 51.},
    {30., 36., 41., 46., 52.}
  };
  static const Double_t kTbl2Ph[4][5] = {
    {104., 102., 101., 100., 99.},
    { 93.,  93.,  92.,  92., 92.},
    { 81.,  83.,  83.,  84., 85.},
    { 70.,  73.,  75.,  76., 77.}
  };
  static const Double_t kWingAz[5] = {-58., -64., -70., -76., -82.};
  static const Double_t kWingY[4]  = {-27.1, -5.7, 16.3, 38.4};

  Int_t w = (wallID >= 0 && wallID < 3) ? wallID : (unitID / 20);
  if (w < 0 || w >= 3) return TVector3(0., 0., 1.);
  Int_t local = unitID % 20;
  Int_t row   = local % 4;
  Int_t col   = local / 4;
  if (row < 0 || row >= 4 || col < 0 || col >= 5) return TVector3(0., 0., 1.);

  if (w == 0 || w == 1) {
    Double_t r  = kTbl2R[row][col];
    Double_t th = kTbl2Th[row][col] * TMath::DegToRad();
    Double_t ph = ((w == 1) ? -kTbl2Ph[row][col] : kTbl2Ph[row][col]) * TMath::DegToRad();
    return TVector3(-r * TMath::Sin(th) * TMath::Sin(ph),
                     r * TMath::Sin(th) * TMath::Cos(ph),
                     r * TMath::Cos(th)).Unit();
  }
  Double_t az = kWingAz[col] * TMath::DegToRad();
  return TVector3(219.5 * TMath::Sin(az), kWingY[row], 219.5 * TMath::Cos(az)).Unit();
}

void ComputeYPt(Double_t eKinMeV, Double_t massMeV, Double_t thetaRad,
                Double_t& yLab, Double_t& pTGeV) {
  Double_t eTot = eKinMeV + massMeV;
  Double_t pMeV = TMath::Sqrt(TMath::Max(0., eKinMeV * (eKinMeV + 2.0 * massMeV)));
  Double_t pz   = pMeV * TMath::Cos(thetaRad);
  Double_t pt   = pMeV * TMath::Sin(thetaRad);
  pTGeV = pt * 1e-3;
  yLab  = (eTot > pz && (eTot - pz) > 1e-9)
          ? 0.5 * TMath::Log((eTot + pz) / (eTot - pz))
          : 0.0;
}
} // namespace

void analyze_imqmd_spectra(TString recoFile = "build/imqmd_reco.root",
                           TString outRoot  = "build/imqmd_spectra.root",
                           TString outPng   = "build/imqmd_spectra_ypT.png") {
  gStyle->SetOptStat(1110);
  gStyle->SetPalette(kViridis);

  TFile* fIn = TFile::Open(recoFile, "READ");
  if (!fIn || fIn->IsZombie()) {
    std::cerr << "[ERROR] Cannot open " << recoFile << std::endl;
    return;
  }
  TTree* tree = static_cast<TTree*>(fIn->Get("cbmsim"));
  if (!tree) {
    std::cerr << "[ERROR] No cbmsim tree in " << recoFile << std::endl;
    fIn->Close();
    return;
  }

  TClonesArray* tracks   = nullptr;
  TClonesArray* neutrons = nullptr;
  if (tree->GetBranch("CshineRecoTrack"))   tree->SetBranchAddress("CshineRecoTrack",   &tracks);
  if (tree->GetBranch("CshineRecoNeutron")) tree->SetBranchAddress("CshineRecoNeutron", &neutrons);

  TH1D* hNeuEn   = new TH1D("hNeuEn",   "Neutron Kinetic Energy Spectrum;E_{n} (MeV);Counts", 80, 0., 80.);
  TH1D* hNeuTof  = new TH1D("hNeuTof",  "Neutron TOF (clean);TOF (ns);Counts", 100, 0., 100.);
  TH2D* hNeuYPt  = new TH2D("hNeuYPt",  "Neutron Phase Space (y_{lab} vs p_{T});y_{lab};p_{T} (GeV/c)", 70, -0.15, 0.55, 60, 0., 0.45);
  TH1D* hSsdEtot = new TH1D("hSsdEtot", "SSDT Total Energy Spectrum;E_{tot} (MeV);Counts", 100, 0., 120.);
  TH2D* hSsdDeE  = new TH2D("hSsdDeE",  "SSDT #DeltaE_{L2} vs E_{CsI};E_{CsI} (MeV);#DeltaE_{L2} (MeV)", 100, 0., 120., 80, 0., 25.);
  TH2D* hSsdYPt  = new TH2D("hSsdYPt",  "SSDT Phase Space (p-mass eq.);y_{lab};p_{T} (GeV/c)", 70, -0.15, 0.55, 60, 0., 0.55);

  Long64_t nEv = tree->GetEntries();
  Long64_t nSsd = 0, nNeu = 0;
  for (Long64_t ev = 0; ev < nEv; ++ev) {
    tree->GetEntry(ev);
    if (tracks) {
      for (Int_t i = 0; i < tracks->GetEntriesFast(); ++i) {
        auto* tr = static_cast<CshineRecoTrack*>(tracks->At(i));
        if (!tr || tr->GetETotMeV() <= 0.) continue;
        ++nSsd;
        hSsdEtot->Fill(tr->GetETotMeV());
        if (tr->GetECsiMeV() > 0. && tr->GetEL2MeV() > 0.) {
          hSsdDeE->Fill(tr->GetECsiMeV(), tr->GetEL2MeV());
        }
        if (tr->GetThetaDeg() > 0.) {
          Double_t yLab = 0., pT = 0.;
          ComputeYPt(tr->GetETotMeV(), kProtonMassMeV, tr->GetThetaDeg() * TMath::DegToRad(), yLab, pT);
          hSsdYPt->Fill(yLab, pT);
        }
      }
    }
    if (neutrons) {
      for (Int_t i = 0; i < neutrons->GetEntriesFast(); ++i) {
        auto* n = static_cast<CshineRecoNeutron*>(neutrons->At(i));
        if (!n || n->IsCrosstalk() || n->IsGamma() || n->GetEnergyMeV() <= 0.) continue;
        ++nNeu;
        hNeuEn->Fill(n->GetEnergyMeV());
        if (n->GetTofNs() > 0.) hNeuTof->Fill(n->GetTofNs());
        TVector3 dir = GetNeutronUnitDir(n->GetWallID(), n->GetUnitID());
        Double_t yLab = 0., pT = 0.;
        ComputeYPt(n->GetEnergyMeV(), kNeutronMassMeV, dir.Theta(), yLab, pT);
        hNeuYPt->Fill(yLab, pT);
      }
    }
  }

  TFile* fOut = TFile::Open(outRoot, "RECREATE");
  hNeuEn->Write();
  hNeuTof->Write();
  hNeuYPt->Write();
  hSsdEtot->Write();
  hSsdDeE->Write();
  hSsdYPt->Write();
  fOut->Close();

  TCanvas* c = new TCanvas("cImqmd", "ImQMD Sn124+Sn124 @ 25 MeV/u", 1800, 950);
  c->Divide(3, 2);
  c->cd(1); gPad->SetLogy(); hNeuEn->SetLineColor(kBlue + 1); hNeuEn->SetLineWidth(2); hNeuEn->Draw();
  c->cd(2); gPad->SetLogy(); hNeuTof->SetLineColor(kAzure + 2); hNeuTof->SetLineWidth(2); hNeuTof->Draw();
  c->cd(3); gPad->SetRightMargin(0.14); hNeuYPt->Draw("COLZ");
  TLine* lCm1 = new TLine(0.1155, 0., 0.1155, 0.45); lCm1->SetLineColor(kRed); lCm1->SetLineStyle(2); lCm1->Draw();
  c->cd(4); gPad->SetLogy(); hSsdEtot->SetLineColor(kRed + 1); hSsdEtot->SetLineWidth(2); hSsdEtot->Draw();
  c->cd(5); gPad->SetRightMargin(0.14); gPad->SetLogz(); hSsdDeE->Draw("COLZ");
  c->cd(6); gPad->SetRightMargin(0.14); hSsdYPt->Draw("COLZ");
  TLine* lCm2 = new TLine(0.1155, 0., 0.1155, 0.55); lCm2->SetLineColor(kRed); lCm2->SetLineStyle(2); lCm2->Draw();
  c->SaveAs(outPng);

  fIn->Close();
  std::cout << "[OK] ImQMD spectra & (y, pT) finished (" << nEv << " events): SSD=" << nSsd
            << ", Neutrons=" << nNeu << " -> " << outPng << std::endl;
}
