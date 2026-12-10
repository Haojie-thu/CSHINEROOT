void convert_GEMINI() {
  gSystem->mkdir("Data_GEMINI_nn", kTRUE);
  gSystem->mkdir("Data_GEMINI_pp", kTRUE);
  const char* dirs[2] = {"../../Result2_ImQMDCFnn/", "../../Result2_ImQMDCFpp/"};
  const char* pre[2]  = {"CF_nn_", "CF_pp_"};
  const char* out[2]  = {"Data_GEMINI_nn", "Data_GEMINI_pp"};
  for (int s = 0; s < 2; s++) {
    TFile *fin = TFile::Open(Form("%sCF_GEMINI_.root", dirs[s]));
    if (!fin) { cout << "no CF file " << s << endl; continue; }
    TIter it(fin->GetListOfKeys());
    TKey *k; int n = 0;
    while ((k = (TKey*)it())) {
      TString nm = k->GetName();
      if (!nm.BeginsWith(pre[s])) continue;
      TProfile *p = (TProfile*)fin->Get(nm);
      if (!p) continue;
      TString tag = nm; tag.Remove(0, strlen(pre[s]));
      TH1D *h = new TH1D("Real_correlation", "", p->GetNbinsX(),
                         p->GetXaxis()->GetXmin(), p->GetXaxis()->GetXmax());
      for (int b = 1; b <= p->GetNbinsX(); b++) {
        h->SetBinContent(b, p->GetBinContent(b));
        h->SetBinError(b, p->GetBinError(b));
      }
      TFile *fo = new TFile(Form("%s/RealCF_allError_%s.root", out[s], tag.Data()), "RECREATE");
      h->Write(); fo->Close(); delete fo; delete h; n++;
    }
    fin->Close();
    cout << "converted species " << s << ": " << n << " tags" << endl;
  }
}
