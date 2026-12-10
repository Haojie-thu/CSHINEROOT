#include <iostream>
#include <vector>
#include <string>
#include <map>
#include <set>

#include "TFile.h"
#include "TTree.h"
#include "TH1D.h"
#include "TH2D.h"
#include "TGraph.h"
#include "TMultiGraph.h"
#include "TCanvas.h"
#include "TLegend.h"
#include "TSystem.h"
#include "TLorentzVector.h"
#include "TVector3.h"
#include "TMath.h"

using namespace std;

//====================================================
// 两粒子质心系相对位置 r*
//====================================================
double GetRstar(float px1,float py1,float pz1,float E1,
                float x1 ,float y1 ,float z1,
                float px2,float py2,float pz2,float E2,
                float x2 ,float y2 ,float z2)
{
    TLorentzVector p1(px1,py1,pz1,E1);
    TLorentzVector p2(px2,py2,pz2,E2);

    TLorentzVector P = p1 + p2;
    TVector3 beta = P.BoostVector();

    TLorentzVector dr(x1-x2,y1-y2,z1-z2,0.0);
    dr.Boost(-beta);

    return dr.Vect().Mag();
}

//====================================================
// 角度筛选函数
//====================================================
bool IsNeutronAccepted(double theta_deg, double phi_deg) {
    return (theta_deg > 26.0 && theta_deg < 54.0 &&
            phi_deg   > 68.0 && phi_deg   < 107.0);
}

bool IsProtonAccepted(double theta_deg, double phi_deg) {
    bool theta_ok1 = (theta_deg > 27.0 && theta_deg < 35.0);
    bool theta_ok2 = (theta_deg > 44.0 && theta_deg < 58.0);
    bool phi_ok1   = (phi_deg   > 100.0 && phi_deg   < 120.0);
    bool phi_ok2   = (phi_deg   > 70.0  && phi_deg   < 90.0);
    bool phi_ok3   = (phi_deg   > 40.0  && phi_deg   < 64.0);
    return (theta_ok1 && (phi_ok1 || phi_ok2 || phi_ok3)) ||
           (theta_ok2 && (phi_ok1 || phi_ok2 || phi_ok3));
}

//动量筛选函数
bool IsNeutronMomentumAccepted(double px, double py, double pz) {
    double p = sqrt(px*px + py*py + pz*pz);
    return (p > 0.075 && p < 0.385); 
}

bool IsProtonMomentumAccepted(double px, double py, double pz) {
    double p = sqrt(px*px + py*py + pz*pz);
    return (p < 0.294); 
}



//====================================================
// 主函数
//====================================================
void Analyse()
{
    //-----------------------------------------
    // 参数列表（与 BuildRootTree.C 保持一致）
    //-----------------------------------------

    const int len_model = 1;
    const int len_g = 1;
    const int len_b = 4;
    const int len_t = 10;
    string modelList[len_model] = {"GEMINI"};
    // string gList[len_g] = {"g05","g15","g20","LNS","SKRA","SQMC700"};
    string gList[len_g] = {""};
    string bList[len_b] = {"4.16","5.63","7.49","9.52"};
    // string bList[len_b] = {"0.00"};
    double timeList[len_t] = {100,200,300,400,500,600,700,800,900,1000}; 
    // double timeList[len_t] = {15,20,25,30,35,40}; 


    const Long64_t MAXPAIR = 500000;
    const double mass_n = 0.93957;  //GeV
   const double mass_p = 0.93827;  //GeV
    const int conum_cut = -1;   // 要求 conum > 1

    //-----------------------------------------
    // 外层循环：模型 + g
    //-----------------------------------------
    for(int im=0; im<len_model; ++im)
    {
        for(int ig=0; ig<len_g; ++ig)
        {
            // 当前 (model, g) 组合对应的输出文件
            TString outFileName = Form(
                "../Result1_analysis/AllDiagnostic_%s_%s.root",
                modelList[im].c_str(),
                gList[ig].c_str()
            );
            TFile *fout = new TFile(outFileName, "RECREATE");
            if(!fout || fout->IsZombie())
            {
                cerr << "Cannot create " << outFileName << endl;
                continue;
            }

            // 用于存储均值数据，便于画图（key: "t", value: map of b -> mean）
            map<double, map<double, double>> meanData_nn;  // t -> (b -> mean)
            map<double, map<double, double>> meanData_pp;

            for(int ib=0; ib<len_b; ++ib)
            {
                for(int it=0; it<len_t; ++it)
                {
                    Long64_t cnt_nn_same = 0;
                    Long64_t cnt_pp_same = 0;

                    double bReal = atof(bList[ib].c_str());
                    double time  = timeList[it];

                    // 输入文件路径（b 保留两位小数）
                    TString infile = Form(
                        "../data1_RootData/%s/%s/b%.2f/Sn124Sn124_%s_b%.2f_t%.0f.root",
                        modelList[im].c_str(),
                        gList[ig].c_str(),
                        bReal,
                        modelList[im].c_str(),
                        bReal,
                        time
                    );

                    TFile *fin = TFile::Open(infile, "READ");
                    if(!fin || fin->IsZombie())
                    {
                        cout << "Cannot open " << infile << ", skipping." << endl;
                        continue;
                    }

                    TTree *tree = (TTree*)fin->Get("tree");
                    if(!tree)
                    {
                        fin->Close();
                        continue;
                    }

                    cout << "Processing " << infile << endl;

                    // 分支读取（原有粒子信息）
                    vector<float> *p_px=0,*p_py=0,*p_pz=0,*p_E=0;
                    vector<float> *p_x=0,*p_y=0,*p_z=0;
                    vector<float> *n_px=0,*n_py=0,*n_pz=0,*n_E=0;
                    vector<float> *n_x=0,*n_y=0,*n_z=0;
                    vector<int> *p_conum=0,*n_conum=0;

                    tree->SetBranchAddress("p_px", &p_px);
                    tree->SetBranchAddress("p_py", &p_py);
                    tree->SetBranchAddress("p_pz", &p_pz);
                    tree->SetBranchAddress("p_E" , &p_E );
                    tree->SetBranchAddress("p_x" , &p_x );
                    tree->SetBranchAddress("p_y" , &p_y );
                    tree->SetBranchAddress("p_z" , &p_z );
                    tree->SetBranchAddress("p_conum", &p_conum);

                    tree->SetBranchAddress("n_px", &n_px);
                    tree->SetBranchAddress("n_py", &n_py);
                    tree->SetBranchAddress("n_pz", &n_pz);
                    tree->SetBranchAddress("n_E" , &n_E );
                    tree->SetBranchAddress("n_x" , &n_x );
                    tree->SetBranchAddress("n_y" , &n_y );
                    tree->SetBranchAddress("n_z" , &n_z );
                    tree->SetBranchAddress("n_conum", &n_conum);

                    // ----- 新增：读取质心坐标分支 -----
                    float cm_x=0, cm_y=0, cm_z=0;
                    float proj_x=0, proj_y=0, proj_z=0;
                    float targ_x=0, targ_y=0, targ_z=0;
                    tree->SetBranchAddress("cm_x", &cm_x);
                    tree->SetBranchAddress("cm_y", &cm_y);
                    tree->SetBranchAddress("cm_z", &cm_z);
                    tree->SetBranchAddress("proj_x", &proj_x);
                    tree->SetBranchAddress("proj_y", &proj_y);
                    tree->SetBranchAddress("proj_z", &proj_z);
                    tree->SetBranchAddress("targ_x", &targ_x);
                    tree->SetBranchAddress("targ_y", &targ_y);
                    tree->SetBranchAddress("targ_z", &targ_z);

                    // 直方图标签（只包含 b 和 t）
                    TString tag = Form("b%.2f_t%.0f", bReal, time);

                    // 原有的直方图
                    TH1D *hR_nn_same = new TH1D("hR_nn_same_"+tag, "", 200, 0, 100);
                    TH1D *hR_pp_same = new TH1D("hR_pp_same_"+tag, "", 200, 0, 100);
                    TH2D *hpty_p = new TH2D("hpty_p_"+tag, "", 120, -1.2, 1.2, 120, 0, 1.2);
                    TH2D *hpty_n = new TH2D("hpty_n_"+tag, "", 120, -1.2, 1.2, 120, 0, 1.2);
                    TH1D *hconum_p = new TH1D("conum_p_"+tag, "", 20, 0, 20);
                    TH1D *hconum_n = new TH1D("conum_n_"+tag, "", 20, 0, 20);

                    // ----- 新增：弹核和靶核的 z 分布 -----
                    TH1D *hProjZ = new TH1D("hProjZ_"+tag, "", 100, -30, 30);
                    TH1D *hTargZ = new TH1D("hTargZ_"+tag, "", 100, -30, 30);

                    // ----- 新增：质子和中子的动能谱（lab 与 c.m. 系，单位 MeV） -----
                    // p_E 为总能量(GeV)，动能 = E - m；c.m. 系沿用与 hpty 相同的 beta_cm 变换
                    TH1D *hEkinLab_p = new TH1D("hEkinLab_p_"+tag, "", 200, 0, 400);
                    TH1D *hEkinLab_n = new TH1D("hEkinLab_n_"+tag, "", 200, 0, 400);
                    TH1D *hEkin_p    = new TH1D("hEkin_p_"+tag,    "", 200, 0, 400);
                    TH1D *hEkin_n    = new TH1D("hEkin_n_"+tag,    "", 200, 0, 400);
                    hEkinLab_p->Sumw2();
                    hEkinLab_n->Sumw2();
                    hEkin_p->Sumw2();
                    hEkin_n->Sumw2();
                    hEkinLab_p->GetXaxis()->SetTitle("E_{kin}^{lab} (MeV)");
                    hEkinLab_n->GetXaxis()->SetTitle("E_{kin}^{lab} (MeV)");
                    hEkin_p->GetXaxis()->SetTitle("E_{kin}^{cm} (MeV)");
                    hEkin_n->GetXaxis()->SetTitle("E_{kin}^{cm} (MeV)");

                    // 事件循环
                    Long64_t nent = tree->GetEntries();
                    const double beta_cm = 0.113;

                    for(Long64_t ievt=0; ievt<nent; ++ievt)
                    {
                        tree->GetEntry(ievt);

                        // ----- 填充质心分布 -----
                        hProjZ->Fill(proj_z);
                        hTargZ->Fill(targ_z);

                        // ---- 单粒子谱（质子） ----
                        for(size_t i=0; i<p_E->size(); ++i)
                        {
                            if((*p_conum)[i] <= conum_cut) continue;
                            TLorentzVector pLab_raw((*p_px)[i], (*p_py)[i], (*p_pz)[i], (*p_E)[i]);
                            double theta = pLab_raw.Theta() * TMath::RadToDeg();
                            double phi   = pLab_raw.Phi()   * TMath::RadToDeg();
                            // if (!IsProtonAccepted(theta, phi)) continue;
                            // if (!IsProtonMomentumAccepted((*p_px)[i], (*p_py)[i], (*p_pz)[i])) continue;

                            hconum_p->Fill((*p_conum)[i]);

                            TLorentzVector pLab = pLab_raw;
                            pLab.Boost(0, 0, beta_cm);
                            hpty_p->Fill(pLab.Rapidity(), pLab.Pt()/mass_p);

                            // ----- 新增：填充质子动能谱 -----
                            hEkinLab_p->Fill((pLab_raw.Energy() - mass_p) * 1000.0);
                            hEkin_p->Fill((pLab.Energy() - mass_p) * 1000.0);
                        }

                        // ---- 单粒子谱（中子） ----
                        for(size_t i=0; i<n_E->size(); ++i)
                        {
                            if((*n_conum)[i] <= conum_cut) continue;
                            TLorentzVector nLab_raw((*n_px)[i], (*n_py)[i], (*n_pz)[i], (*n_E)[i]);
                            double theta = nLab_raw.Theta() * TMath::RadToDeg();
                            double phi   = nLab_raw.Phi()   * TMath::RadToDeg();
                            // if (!IsNeutronAccepted(theta, phi)) continue;
                            // if (!IsNeutronMomentumAccepted((*n_px)[i], (*n_py)[i], (*n_pz)[i])) continue;

                            hconum_n->Fill((*n_conum)[i]);

                            TLorentzVector nLab = nLab_raw;
                            nLab.Boost(0, 0, beta_cm);
                            hpty_n->Fill(nLab.Rapidity(), nLab.Pt()/mass_n);

                            // ----- 新增：填充中子动能谱 -----
                            hEkinLab_n->Fill((nLab_raw.Energy() - mass_n) * 1000.0);
                            hEkin_n->Fill((nLab.Energy() - mass_n) * 1000.0);
                        }

                        // ---- nn same ----
                        if(cnt_nn_same < MAXPAIR)
                        {
                            for(size_t i=0; i<n_E->size(); ++i)
                            {
                                TLorentzVector n1_raw((*n_px)[i], (*n_py)[i], (*n_pz)[i], (*n_E)[i]);
                                double theta1 = n1_raw.Theta() * TMath::RadToDeg();
                                double phi1   = n1_raw.Phi()   * TMath::RadToDeg();
                                // if (!IsNeutronAccepted(theta1, phi1)) continue;

                                for(size_t j=i+1; j<n_E->size(); ++j)
                                {
                                    TLorentzVector n2_raw((*n_px)[j], (*n_py)[j], (*n_pz)[j], (*n_E)[j]);
                                    double theta2 = n2_raw.Theta() * TMath::RadToDeg();
                                    double phi2   = n2_raw.Phi()   * TMath::RadToDeg();
                                    // if (!IsNeutronAccepted(theta2, phi2)) continue;

                                    double r = GetRstar(
                                        (*n_px)[i],(*n_py)[i],(*n_pz)[i],(*n_E)[i],
                                        (*n_x )[i],(*n_y )[i],(*n_z )[i],
                                        (*n_px)[j],(*n_py)[j],(*n_pz)[j],(*n_E)[j],
                                        (*n_x )[j],(*n_y )[j],(*n_z )[j]
                                    );
                                    if((*n_conum)[i] > conum_cut && (*n_conum)[j] > conum_cut)
                                    {
                                        hR_nn_same->Fill(r);
                                        ++cnt_nn_same;
                                    }
                                }
                            }
                        }

                        // ---- pp same ----
                        if(cnt_pp_same < MAXPAIR)
                        {
                            for(size_t i=0; i<p_E->size(); ++i)
                            {
                                TLorentzVector p1_raw((*p_px)[i], (*p_py)[i], (*p_pz)[i], (*p_E)[i]);
                                double theta1 = p1_raw.Theta() * TMath::RadToDeg();
                                double phi1   = p1_raw.Phi()   * TMath::RadToDeg();
                                // if (!IsProtonAccepted(theta1, phi1)) continue;

                                for(size_t j=i+1; j<p_E->size(); ++j)
                                {
                                    TLorentzVector p2_raw((*p_px)[j], (*p_py)[j], (*p_pz)[j], (*p_E)[j]);
                                    double theta2 = p2_raw.Theta() * TMath::RadToDeg();
                                    double phi2   = p2_raw.Phi()   * TMath::RadToDeg();
                                    // if (!IsProtonAccepted(theta2, phi2)) continue;

                                    double r = GetRstar(
                                        (*p_px)[i],(*p_py)[i],(*p_pz)[i],(*p_E)[i],
                                        (*p_x )[i],(*p_y )[i],(*p_z )[i],
                                        (*p_px)[j],(*p_py)[j],(*p_pz)[j],(*p_E)[j],
                                        (*p_x )[j],(*p_y )[j],(*p_z )[j]
                                    );
                                    if((*p_conum)[i] > conum_cut && (*p_conum)[j] > conum_cut)
                                    {
                                        hR_pp_same->Fill(r);
                                        ++cnt_pp_same;
                                    }
                                }
                            }
                        }
                    }

                    // 保存均值数据（用于后续画图）
                    double mean_nn = hR_nn_same->GetMean();
                    double mean_pp = hR_pp_same->GetMean();
                    meanData_nn[time][bReal] = mean_nn;
                    meanData_pp[time][bReal] = mean_pp;

                    // 写入所有直方图到当前输出文件
                    fout->cd();
                    hR_nn_same->Write();
                    hR_pp_same->Write();
                    hpty_p->Write();
                    hpty_n->Write();
                    hconum_p->Write();
                    hconum_n->Write();
                    // ----- 新增的 z 分布直方图 -----
                    hProjZ->Write();
                    hTargZ->Write();
                    // ----- 新增：动能谱直方图 -----
                    hEkinLab_p->Write();
                    hEkinLab_n->Write();
                    hEkin_p->Write();
                    hEkin_n->Write();

                    // ----- 新增：动能谱画布（左 lab / 右 c.m.，p/n 对比，对数纵轴） -----
                    TCanvas *cEkin = new TCanvas("cEkin_"+tag,
                                                 Form("E_{kin} spectra %s (model=%s, g=%s)",
                                                      tag.Data(), modelList[im].c_str(), gList[ig].c_str()),
                                                 1200, 500);
                    cEkin->Divide(2, 1);

                    cEkin->cd(1);
                    gPad->SetLogy();
                    hEkinLab_p->SetLineColor(kRed);  hEkinLab_p->SetLineWidth(2);
                    hEkinLab_n->SetLineColor(kBlue); hEkinLab_n->SetLineWidth(2);
                    hEkinLab_p->Draw();
                    hEkinLab_n->Draw("SAME");
                    TLegend *legEkinLab = new TLegend(0.62, 0.68, 0.88, 0.88);
                    legEkinLab->SetBorderSize(0);
                    legEkinLab->SetFillStyle(0);
                    legEkinLab->AddEntry(hEkinLab_p, "p (lab)", "L");
                    legEkinLab->AddEntry(hEkinLab_n, "n (lab)", "L");
                    legEkinLab->Draw();

                    cEkin->cd(2);
                    gPad->SetLogy();
                    hEkin_p->SetLineColor(kRed);  hEkin_p->SetLineWidth(2);
                    hEkin_n->SetLineColor(kBlue); hEkin_n->SetLineWidth(2);
                    hEkin_p->Draw();
                    hEkin_n->Draw("SAME");
                    TLegend *legEkin = new TLegend(0.62, 0.68, 0.88, 0.88);
                    legEkin->SetBorderSize(0);
                    legEkin->SetFillStyle(0);
                    legEkin->AddEntry(hEkin_p, "p (c.m.)", "L");
                    legEkin->AddEntry(hEkin_n, "n (c.m.)", "L");
                    legEkin->Draw();

                    fout->cd();
                    cEkin->Write();

                    // 清理
                    delete cEkin;
                    delete hR_nn_same;
                    delete hR_pp_same;
                    delete hpty_p;
                    delete hpty_n;
                    delete hconum_p;
                    delete hconum_n;
                    delete hProjZ;
                    delete hTargZ;
                    delete hEkinLab_p;
                    delete hEkinLab_n;
                    delete hEkin_p;
                    delete hEkin_n;

                    fin->Close();
                    delete fin;
                }
            }

            //-----------------------------------------
            // 绘制均值随 b 的变化（nn 和 pp）—— 保留原功能
            //-----------------------------------------
            vector<double> tList;
            for(auto &kv : meanData_nn)
                tList.push_back(kv.first);
            sort(tList.begin(), tList.end());

            if(tList.size() > 0)
            {
                // ----- nn -----
                TCanvas *c_nn = new TCanvas("c_nn", "nn source size", 800, 600);
                TMultiGraph *mg_nn = new TMultiGraph();
                mg_nn->SetTitle(Form("nn source size (model=%s, g=%s); b (fm); <r*> (fm)",
                                     modelList[im].c_str(), gList[ig].c_str()));

                // ----- pp -----
                TCanvas *c_pp = new TCanvas("c_pp", "pp source size", 800, 600);
                TMultiGraph *mg_pp = new TMultiGraph();
                mg_pp->SetTitle(Form("pp source size (model=%s, g=%s); b (fm); <r*> (fm)",
                                     modelList[im].c_str(), gList[ig].c_str()));

                int colors[] = {kRed, kBlue, kGreen+2, kMagenta+1, kOrange+1,
                                kCyan+2, kViolet+1, kTeal+1, kAzure+1, kPink+1};
                int markers[] = {20,21,22,23,24,25,26,27,28,29};

                int idx = 0;
                for(double t : tList)
                {
                    auto &map_nn = meanData_nn[t];
                    auto &map_pp = meanData_pp[t];

                    int n = map_nn.size();
                    vector<double> bVals, means_nn, means_pp;
                    for(auto &p : map_nn)
                    {
                        bVals.push_back(p.first);
                        means_nn.push_back(p.second);
                    }
                    for(double b : bVals)
                        means_pp.push_back(map_pp[b]);

                    TGraph *gr_nn = new TGraph(n, &bVals[0], &means_nn[0]);
                    gr_nn->SetMarkerStyle(markers[idx % 10]);
                    gr_nn->SetMarkerColor(colors[idx % 10]);
                    gr_nn->SetLineColor(colors[idx % 10]);
                    gr_nn->SetLineWidth(2);
                    gr_nn->SetMarkerSize(1.2);
                    gr_nn->SetName(Form("t=%.0f", t));

                    TGraph *gr_pp = new TGraph(n, &bVals[0], &means_pp[0]);
                    gr_pp->SetMarkerStyle(markers[idx % 10]);
                    gr_pp->SetMarkerColor(colors[idx % 10]);
                    gr_pp->SetLineColor(colors[idx % 10]);
                    gr_pp->SetLineWidth(2);
                    gr_pp->SetMarkerSize(1.2);
                    gr_pp->SetName(Form("t=%.0f", t));

                    mg_nn->Add(gr_nn, "PLC");
                    mg_pp->Add(gr_pp, "PLC");

                    ++idx;
                }

                // 绘制 nn
                c_nn->cd();
                mg_nn->Draw("A");
                mg_nn->GetXaxis()->SetTitle("b (fm)");
                mg_nn->GetYaxis()->SetTitle("#langle r^{*} #rangle (fm)");
                mg_nn->GetXaxis()->CenterTitle();
                mg_nn->GetYaxis()->CenterTitle();

                TLegend *leg_nn = new TLegend(0.6, 0.7, 0.85, 0.88);
                leg_nn->SetBorderSize(0);
                leg_nn->SetFillStyle(0);
                leg_nn->SetTextSize(0.035);
                TList *list_nn = mg_nn->GetListOfGraphs();
                TIter it_nn(list_nn);
                TGraph *gr;
                while((gr = (TGraph*)it_nn()))
                    leg_nn->AddEntry(gr, gr->GetName(), "PL");
                leg_nn->Draw();

                // 绘制 pp
                c_pp->cd();
                mg_pp->Draw("A");
                mg_pp->GetXaxis()->SetTitle("b (fm)");
                mg_pp->GetYaxis()->SetTitle("#langle r^{*} #rangle (fm)");
                mg_pp->GetXaxis()->CenterTitle();
                mg_pp->GetYaxis()->CenterTitle();

                TLegend *leg_pp = new TLegend(0.6, 0.7, 0.85, 0.88);
                leg_pp->SetBorderSize(0);
                leg_pp->SetFillStyle(0);
                leg_pp->SetTextSize(0.035);
                TList *list_pp = mg_pp->GetListOfGraphs();
                TIter it_pp(list_pp);
                while((gr = (TGraph*)it_pp()))
                    leg_pp->AddEntry(gr, gr->GetName(), "PL");
                leg_pp->Draw();

                // 写入输出文件
                fout->cd();
                c_nn->Write();
                c_pp->Write();
                mg_nn->Write(Form("mg_nn"));
                mg_pp->Write(Form("mg_pp"));

                delete c_nn;
                delete c_pp;
                delete mg_nn;
                delete mg_pp;
            }

            fout->Close();
            delete fout;
            cout << "Saved " << outFileName << endl;
        }
    }

    cout << "All diagnostic spectra saved to separate files." << endl;
}