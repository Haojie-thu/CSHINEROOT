void cmpfig() {
  gStyle->SetOptStat(0);
  // ================= (1) nn: 实验(M5) vs 模型(b4.16 t100) =================
  TFile *fen = TFile::Open("/nas/data/haojie/CSHINE/NNPPCFanalyze/step4_EXP_Fit/nn/Data/RealCF_allError_M5.root");
  TH1D *hen = (TH1D*)fen->Get("Real_correlation");
  TFile *fgn = TFile::Open("/nas/data/haojie/CSHINE/NNPPCFanalyze/Result2_ImQMDCFnn/CF_GEMINI_.root");
  TProfile *pgn = (TProfile*)fgn->Get("CF_nn_b4.16_t100");
  TCanvas *c1 = new TCanvas("c1", "nn", 800, 600);
  hen->SetMarkerStyle(20); hen->SetMarkerSize(1.1);
  hen->GetXaxis()->SetRangeUser(0, 60);
  hen->GetYaxis()->SetRangeUser(0.7, 6.8);
  hen->Draw("PE");
  pgn->SetLineColor(kRed); pgn->SetLineWidth(2);
  pgn->Draw("L SAME");
  TLegend *l1 = new TLegend(0.45, 0.55, 0.88, 0.80);
  l1->SetBorderSize(0); l1->SetFillStyle(0);
  l1->AddEntry(hen, "CSHINE data (M5)", "PE");
  l1->AddEntry(pgn, "ImQMD+GEMINI (b=4.16, t=100)", "L");
  l1->Draw();
  c1->Print("/nas/data/haojie/CSHINE/NNPPCFanalyze/Result2_ImQMDCFnn/png_GEMINI/cmp_nn_data_vs_model.png");
  // ================= (2) pp: 实验(M5) vs 模型(b4.16 t100) =================
  TFile *fep = TFile::Open("/nas/data/haojie/CSHINE/NNPPCFanalyze/step4_EXP_Fit/pp/Data/pp_CF_RandomMix_without3_4_45_M5.root");
  TH1D *hep = (TH1D*)fep->Get("pp_CF");
  TFile *fgp = TFile::Open("/nas/data/haojie/CSHINE/NNPPCFanalyze/Result2_ImQMDCFpp/CF_GEMINI_.root");
  TProfile *pgp = (TProfile*)fgp->Get("CF_pp_b4.16_t100");
  TCanvas *c2 = new TCanvas("c2", "pp", 800, 600);
  hep->SetMarkerStyle(21); hep->SetMarkerSize(1.1);
  hep->GetXaxis()->SetRangeUser(0, 60);
  hep->GetYaxis()->SetRangeUser(0.4, 2.3);
  hep->Draw("PE");
  pgp->SetLineColor(kRed); pgp->SetLineWidth(2);
  pgp->Draw("L SAME");
  TLegend *l2 = new TLegend(0.45, 0.55, 0.88, 0.80);
  l2->SetBorderSize(0); l2->SetFillStyle(0);
  l2->AddEntry(hep, "CSHINE data (M5)", "PE");
  l2->AddEntry(pgp, "ImQMD+GEMINI (b=4.16, t=100)", "L");
  l2->Draw();
  c2->Print("/nas/data/haojie/CSHINE/NNPPCFanalyze/Result2_ImQMDCFpp/png_GEMINI/cmp_pp_data_vs_model.png");
  // ================= (3) nn: TRC 演化 =================
  TCanvas *c3 = new TCanvas("c3", "nn TRC", 800, 600);
  c3->SetLogy();
  int tt[4] = {100,200,500,900};
  int cc[4] = {kBlack, kBlue, kRed, kGreen+2};
  TLegend *l3 = new TLegend(0.55, 0.55, 0.88, 0.85);
  l3->SetBorderSize(0); l3->SetFillStyle(0);
  for (int i=0;i<4;i++) {
    TProfile *p = (TProfile*)fgn->Get(Form("CF_nn_b4.16_t%d", tt[i]));
    p->SetLineColor(cc[i]); p->SetLineWidth(2);
    p->GetXaxis()->SetRangeUser(0, 60);
    p->GetYaxis()->SetRangeUser(0.7, 5.0);
    if (i==0) p->Draw("L"); else p->Draw("L SAME");
    l3->AddEntry(p, Form("t = %d fm/c", tt[i]), "L");
  }
  l3->Draw();
  c3->Print("/nas/data/haojie/CSHINE/NNPPCFanalyze/Result2_ImQMDCFnn/png_GEMINI/evol_nn_TRC.png");
  // ================= (4) pp: TRC 演化 =================
  TCanvas *c4 = new TCanvas("c4", "pp TRC", 800, 600);
  // pp 纵轴用线性坐标(数据范围0.4~4.6, 无需log)
  TLegend *l4 = new TLegend(0.55, 0.55, 0.88, 0.85);
  l4->SetBorderSize(0); l4->SetFillStyle(0);
  for (int i=0;i<4;i++) {
    TProfile *p = (TProfile*)fgp->Get(Form("CF_pp_b4.16_t%d", tt[i]));
    p->SetLineColor(cc[i]); p->SetLineWidth(2);
    p->GetXaxis()->SetRangeUser(0, 60);
    p->GetYaxis()->SetRangeUser(0.7, 5.0);
    if (i==0) p->Draw("L"); else p->Draw("L SAME");
    l4->AddEntry(p, Form("t = %d fm/c", tt[i]), "L");
  }
  l4->Draw();
  c4->Print("/nas/data/haojie/CSHINE/NNPPCFanalyze/Result2_ImQMDCFpp/png_GEMINI/evol_pp_TRC.png");
  cout << "4 comparison/evolution figures done" << endl;
}
