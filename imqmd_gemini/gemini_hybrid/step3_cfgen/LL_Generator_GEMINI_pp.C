R__LOAD_LIBRARY(libgsl.so)
R__LOAD_LIBRARY(libgslcblas.so)

#include "TFile.h"
#include "TTree.h"
#include "TRandom.h"
#include "TMath.h"
#include "TProfile.h"
#include "TLorentzVector.h"
#include <iostream>
#include "TCanvas.h"
#include "TChain.h"
#include "TH2.h"
#include "TLorentzVector.h"
#include <iostream>
#include <complex>
#include <sys/time.h>
#include <stdio.h>
#include <unistd.h>
#include <gsl/gsl_sf_coulomb.h>
#include <gsl/gsl_sf_hyperg.h>
#include <vector>
#include <string>

using namespace std;

// ------------------------------------------------------------
// 常数与物理定义（pp 专用）
// ------------------------------------------------------------
double m1 = 0.93827;          // 质子质量 [GeV]
double m2 = 0.93827;
double m = m1*m2/(m1+m2);
double mass_n = 0.93957;      // 中子质量（谱中用的）
double mass_p = 0.93827;
double hbar = 0.1973269631;   // GeV*fm/c
double alpha = 0.0072973525693;
double Euler_C = 0.57721566490153286;
double TwoPi = TMath::TwoPi();
int Z = 1;                    // 质子-质子库仑 Z1*Z2

TRandom3 rng(0);

double SampleGamma3(double Ts) {
    return -Ts * std::log(rng.Rndm()) - Ts * std::log(rng.Rndm())
         - Ts * std::log(rng.Rndm()) - Ts * std::log(rng.Rndm())
         - Ts * std::log(rng.Rndm());
}

TVector3 GausVec(double sigma){
    TVector3 vec;
    double x = rng.Gaus(0, sqrt(2)*sigma);
    double y = rng.Gaus(0, sqrt(2)*sigma);
    double z = rng.Gaus(0, sqrt(2)*sigma);
    vec.SetXYZ(x,y,z);
    return vec;
}

TVector3 EXPVec(double Ts){
    TVector3 vec;
    double r = SampleGamma3(Ts);
    double costheta = 2.0*rng.Rndm() - 1.0;
    double sintheta = std::sqrt(1.0 - costheta*costheta);
    double phi = 2.0*TMath::Pi()*rng.Rndm();
    vec.SetXYZ(r*sintheta*cos(phi), r*sintheta*sin(phi), r*costheta);
    return vec;
}

TVector3 SampleSource(double lambda,double sigma,double Ts){
    if (rng.Rndm() < lambda) return GausVec(sigma);
    else return EXPVec(Ts);
}

int Coulomb_FG(double l,double eta,double x,double &F,double &G){
    gsl_sf_result F_gsl,Fp, G_gsl, Gp;
    double exp_F,exp_G;
    int status = gsl_sf_coulomb_wave_FG_e(eta,x,l,0,&F_gsl,&Fp,&G_gsl,&Gp,&exp_F,&exp_G);
    F = F_gsl.val;
    G = G_gsl.val;
    return status;
}

double h_function(double eta){
    double h_value = -Euler_C - log(eta);
    double dh = 1;
    for(int n=1; dh<0.000001; n++){
        dh = eta*eta/(n*(n*n+eta*eta));
        h_value += dh;
    }
    return h_value;
}

double norm2(complex<double> f){ return f.real()*f.real() + f.imag()*f.imag(); }

complex<double> inverse(complex<double> a){ return conj(a)/norm2(a); }

complex<double> F_confluenthyper(complex<long double> a, complex<long double> z){
    complex<long double> f(1,0), df(1,0);
    for(int i=0; ; i++){
        df = df*(a+(long double)i)*z/(long double)((i+1)*(i+1));
        f += df;
        if(abs(df.real())+abs(df.imag()) < 0.000001) break;
    }
    return complex<double>(f.real(), f.imag());
}

// ------------------------------------------------------------
// 函数声明
// ------------------------------------------------------------
void MakeMomentumSpace_pp(const string& model, const string& gamma, float cent, int time, int seed);
void LL_pp_All(const string& model, const string& gamma, float cent, int time, TFile* outFile);

// ------------------------------------------------------------
// 主函数：遍历模型、gamma、b、t
// ------------------------------------------------------------
void LL_Generator_pp(int seed=0) {
    vector<string> modelList = {"GEMINI"};
    // vector<string> gammaList = {"g05","g15","g20","LNS","SKRA","SQMC700"};
    vector<string> gammaList = {""};
    vector<double> bList = {4.16,5.63,7.49,9.52};
    vector<int> tList = {100,200,300,400,500,600,700,800,900,1000}; 
    

    for (const auto& model : modelList) {
        for (const auto& gamma : gammaList) {

            TString outFileName = Form("../Result2_ImQMDCFpp/CF_%s_%s.root", model.c_str(), gamma.c_str());
            TFile* fout = new TFile(outFileName, "RECREATE");
            if (!fout || fout->IsZombie()) {
                cerr << "Cannot create " << outFileName << endl;
                continue;
            }
            cout << "Creating output file: " << outFileName << endl;

            for (double b : bList) {
                for (int t : tList) {
                    MakeMomentumSpace_pp(model, gamma, b, t, seed);
                    LL_pp_All(model, gamma, b, t, fout);
                }
            }

            fout->Close();
            delete fout;
            cout << "Finished " << outFileName << endl;
        }
    }
    cout << "All done." << endl;
}

// ------------------------------------------------------------
// 生成 TTree（包含 pp 动量，无角度筛选）
// ------------------------------------------------------------
void MakeMomentumSpace_pp(const string& model, const string& gamma, float cent, int time, int seed) {
    gRandom->SetSeed(4869 + seed);

    // 读取由 Analyse.C 生成的诊断文件
    TString diagFile = Form("../Result1_analysis/AllDiagnostic_%s_%s.root", model.c_str(), gamma.c_str());
    TFile *fQMD = new TFile(diagFile, "READ");
    if (!fQMD || fQMD->IsZombie()) {
        cerr << "Cannot open " << diagFile << endl;
        return;
    }
    TH2D *hPTY = (TH2D*)fQMD->Get(Form("hpty_p_b%.2f_t%d", cent, time));
    if (!hPTY) {
        cerr << "Cannot find hpty_p_b" << cent << "_t" << time << " in " << diagFile << endl;
        return;
    }

    // 输出中间 TTree 文件
    TString outDir = Form("../data2_p_space/%s_%s", model.c_str(), gamma.c_str());
    gSystem->mkdir(outDir, kTRUE);
    TFile *fout = new TFile(Form("%s/ppMomentum_b%.2f_t%d.root", outDir.Data(), cent, time), "RECREATE");
    TTree *tree = new TTree("pp_Momentum", "pp_Momentum");

    TVector3 k, beta;
    tree->Branch("k", &k);
    tree->Branch("beta", &beta);

    const int N_Bin = 22;
    const int N_count4Bin = 20000;
    TProfile *CF_count = new TProfile("CF_count", "", N_Bin, 0.0, 0.088);

    long long N = (long long)N_Bin * N_count4Bin * 50;
    TLorentzVector p1, p2;
    double y1, ptm1, y2, ptm2;

    for (long long iev=0; iev<N; ++iev) {
        if (iev % 1000000 == 0) cout << "generated " << iev << endl;

        hPTY->GetRandom2(y1, ptm1);
        hPTY->GetRandom2(y2, ptm2);

        double pt1 = ptm1 * mass_p;
        double pt2 = ptm2 * mass_p;
        double phi1 = gRandom->Uniform(0, TwoPi);
        double phi2 = gRandom->Uniform(0, TwoPi);

        double mt1 = sqrt(mass_p*mass_p + pt1*pt1);
        double mt2 = sqrt(mass_p*mass_p + pt2*pt2);

        p1.SetPxPyPzE(pt1*cos(phi1), pt1*sin(phi1), mt1*sinh(y1), mt1*cosh(y1));
        p2.SetPxPyPzE(pt2*cos(phi2), pt2*sin(phi2), mt2*sinh(y2), mt2*cosh(y2));

        // ---- pair CM ----
        beta = -(p1 + p2).BoostVector();
        TLorentzVector p1cm = p1;
        TLorentzVector p2cm = p2;
        p1cm.Boost(beta);
        p2cm.Boost(beta);
        k = 0.5 * (p1cm.Vect() - p2cm.Vect());

        double kstar = k.Mag();
        // if (kstar < 0.004 || kstar > 0.088) continue;
        if (kstar > 0.088) continue;

        CF_count->Fill(kstar, 1);
        int count = CF_count->GetBinEntries(CF_count->FindBin(kstar));
        if (count > N_count4Bin) continue;

        tree->Fill();
    }

    cout << "MakeMomentumSpace_pp done: entries = " << tree->GetEntries() << endl;
    fout->cd();
    tree->Write();
    CF_count->Write();
    fout->Close();
    fQMD->Close();
}

// ------------------------------------------------------------
// 计算 pp 关联函数（包含库仑）并写入输出文件
// ------------------------------------------------------------
void LL_pp_All(const string& model, const string& gamma, float cent, int time, TFile* outFile) {
    // 读取中间 TTree
    TString inFile = Form("../data2_p_space/%s_%s/ppMomentum_b%.2f_t%d.root", model.c_str(), gamma.c_str(), cent, time);
    TFile *fMom = new TFile(inFile, "READ");
    if (!fMom || fMom->IsZombie()) {
        cerr << "Cannot open " << inFile << endl;
        return;
    }
    TTree *MomentemTree = (TTree*)fMom->Get("pp_Momentum");
    if (!MomentemTree) {
        cerr << "No TTree pp_Momentum in " << inFile << endl;
        return;
    }
    TVector3 *k = 0;
    MomentemTree->SetBranchAddress("k", &k);
    Long64_t nevent = MomentemTree->GetEntries();
    cout << "Entries = " << nevent << endl;

    // 读取 r* 分布
    TString diagFile = Form("../Result1_analysis/AllDiagnostic_%s_%s.root", model.c_str(), gamma.c_str());
    TFile *fQMD = new TFile(diagFile, "READ");
    if (!fQMD || fQMD->IsZombie()) {
        cerr << "Cannot open " << diagFile << endl;
        return;
    }
    TH1D *hR = (TH1D*)fQMD->Get(Form("hR_pp_same_b%.2f_t%d", cent, time));
    if (!hR) {
        cerr << "Cannot find hR_pp_same for b=" << cent << " t=" << time << " in " << diagFile << endl;
        return;
    }

    // 输出 TProfile 到 outFile
    outFile->cd();
    TString profName = Form("CF_pp_b%.2f_t%d", cent, time);
    TProfile *CF_LL = new TProfile(profName, "", 22, 0, 88);

    // 散射参数（pp）
    double f0 = 7.8;
    double d0 = 2.8;

    gRandom->SetSeed(4869);

    for (Long64_t n=0; n<nevent; ++n) {
        MomentemTree->GetEntry(n);
        double r_star = hR->GetRandom();
        double k_star = k->Mag() / hbar;
        double cosTheta = gRandom->Uniform(-1,1);
        double k_r = k_star * r_star * cosTheta;
        double kr = k_star * r_star;
        if (k->Mag() > 0.088) continue;
        if(abs(k_r)+abs(kr)>45) continue;

        // 库仑参数
        double eta = alpha * Z * m / (k->Mag());  // k->Mag() 是动量 [GeV]，m1 质量 [GeV]
        double Ac = TwoPi * eta / (exp(TwoPi*eta) - 1);
        double h_eta = h_function(eta);

        double F, G;
        Coulomb_FG(0, eta, kr, F, G);
        complex<double> G_tilde = sqrt(Ac) * complex<double>(G, F);

        complex<double> F_1 = F_confluenthyper(complex<long double>(0, -eta), complex<long double>(0, k_r + kr));
        complex<double> F_2 = F_confluenthyper(complex<long double>(0, -eta), complex<long double>(0, -k_r + kr));
        complex<double> PlaneWave_1 = complex<double>(cos(k_r), -sin(k_r));
        complex<double> PlaneWave_2 = complex<double>(cos(k_r),  sin(k_r));

        complex<double> f_S0 = inverse(complex<double>(1.0/f0 + 0.5*d0*k_star*k_star - 2.0*k_star*eta*h_eta, -k_star*Ac));

        double wei_S0 = 1.0/8.0 * Ac * norm2(PlaneWave_1 * F_1 + f_S0 * G_tilde / r_star
                                           + PlaneWave_2 * F_2 + f_S0 * G_tilde / r_star);
        double wei_S1 = 3.0/8.0 * Ac * norm2(PlaneWave_1 * F_1 - PlaneWave_2 * F_2);

        if (r_star < 5*hbar) {
            wei_S0 = 1.0/8.0 * Ac * norm2(PlaneWave_1 * F_1 + PlaneWave_2 * F_2);
            wei_S1 = 3.0/8.0 * Ac * norm2(PlaneWave_1 * F_1 - PlaneWave_2 * F_2);
        }

        double wei = wei_S0 + wei_S1;

        CF_LL->Fill(k->Mag()*1000.0, wei);
    }

    CF_LL->Write();
    fMom->Close();
    fQMD->Close();
    cout << "LL_pp_All done for b=" << cent << " t=" << time << endl;
}