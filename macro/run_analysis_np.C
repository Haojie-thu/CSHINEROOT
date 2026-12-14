// Basic physics analysis starter macro: reads CshineReco output and fills
// SSDT dE-E, Neutron TOF / E_n (crosstalk-rejected), Gamma cluster E, and Multiplicity histograms.
#include "TFile.h"
#include "TTree.h"
#include "TClonesArray.h"
#include "TH1D.h"
#include "TH2D.h"
#include <iostream>

void run_analysis_np(TString recoFile = "build/imqmd_reco.root",
                     TString outFile  = "build/analysis_np.root") {
  TFile* fIn = TFile::Open(recoFile, "READ");
  if (!fIn || fIn->IsZombie()) {
    std::cerr << "[ERROR] Cannot open " << recoFile << std::endl;
    return;
  }
  TTree* tree = static_cast<TTree*>(fIn->Get("cbmsim"));
  if (!tree) {
    std::cerr << "[ERROR] No cbmsim tree in " << recoFile << std::endl;
    return;
  }

  TClonesArray* tracks   = nullptr;
  TClonesArray* neutrons = nullptr;
  TClonesArray* gammas   = nullptr;
  TClonesArray* summary  = nullptr;
  if (tree->GetBranch("CshineRecoTrack"))    tree->SetBranchAddress("CshineRecoTrack",    &tracks);
  if (tree->GetBranch("CshineRecoNeutron"))  tree->SetBranchAddress("CshineRecoNeutron",  &neutrons);
  if (tree->GetBranch("CshineRecoGamma"))    tree->SetBranchAddress("CshineRecoGamma",    &gammas);
  if (tree->GetBranch("CshineEventSummary")) tree->SetBranchAddress("CshineEventSummary", &summary);

  TH2D* hSsdDeE  = new TH2D("hSsdDeE",  "SSDT #DeltaE-E;E_{CsI} (MeV);#DeltaE_{L2} (MeV)", 100, 0, 120, 100, 0, 30);
  TH1D* hSsdEtot = new TH1D("hSsdEtot", "SSDT Total Energy;E_{tot} (MeV);Counts", 100, 0, 150);
  TH1D* hNeuTof  = new TH1D("hNeuTof",  "Neutron TOF (no crosstalk);TOF (ns);Counts", 100, 0, 80);
  TH1D* hNeuEn   = new TH1D("hNeuEn",   "Reconstructed Neutron Kinetic Energy;E_{n} (MeV);Counts", 100, 0, 100);
  TH1D* hGamE    = new TH1D("hGamE",    "Gamma Cluster Energy (unvetoed);E_{#gamma} (MeV);Counts", 100, 0, 100);
  TH1D* hMult    = new TH1D("hMult",    "Event Multiplicity (Multi array);M;Events", 10, -0.5, 9.5);

  Long64_t nEv = tree->GetEntries();
  Long64_t nSsd = 0, nNeuClean = 0, nNeuXtalk = 0, nNeuGamma = 0, nGam = 0;
  for (Long64_t ev = 0; ev < nEv; ++ev) {
    tree->GetEntry(ev);
    if (tracks) {
      for (Int_t i = 0; i < tracks->GetEntriesFast(); ++i) {
        auto* tr = static_cast<CshineRecoTrack*>(tracks->At(i));
        if (!tr) continue;
        ++nSsd;
        hSsdEtot->Fill(tr->GetETotMeV());
        if (tr->GetECsiMeV() > 0. && tr->GetEL2MeV() > 0.) {
          hSsdDeE->Fill(tr->GetECsiMeV(), tr->GetEL2MeV());
        }
      }
    }
    if (neutrons) {
      for (Int_t i = 0; i < neutrons->GetEntriesFast(); ++i) {
        auto* n = static_cast<CshineRecoNeutron*>(neutrons->At(i));
        if (!n) continue;
        if (n->IsCrosstalk()) { ++nNeuXtalk; continue; }
        if (n->IsGamma())     { ++nNeuGamma; continue; }
        ++nNeuClean;
        if (n->GetTofNs() > 0.)    hNeuTof->Fill(n->GetTofNs());
        if (n->GetEnergyMeV() > 0.) hNeuEn->Fill(n->GetEnergyMeV());
      }
    }
    if (gammas) {
      for (Int_t i = 0; i < gammas->GetEntriesFast(); ++i) {
        auto* g = static_cast<CshineRecoGamma*>(gammas->At(i));
        if (!g || g->IsVetoed()) continue;
        ++nGam;
        hGamE->Fill(g->GetEnergyMeV());
      }
    }
    if (summary && summary->GetEntriesFast() > 0) {
      auto* s = static_cast<CshineEventSummary*>(summary->At(0));
      if (s) hMult->Fill(s->GetMultMulti());
    }
  }

  TFile* fOut = TFile::Open(outFile, "RECREATE");
  hSsdDeE->Write();
  hSsdEtot->Write();
  hNeuTof->Write();
  hNeuEn->Write();
  hGamE->Write();
  hMult->Write();
  fOut->Close();
  fIn->Close();

  std::cout << "[OK] Analysis finished (" << nEv << " events): SSD=" << nSsd
            << ", Neutrons=" << nNeuClean << " (xtalk=" << nNeuXtalk
            << ", gammaFlash=" << nNeuGamma << "), Gammas=" << nGam
            << " -> " << outFile << std::endl;
}
