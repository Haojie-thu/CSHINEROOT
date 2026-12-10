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

using namespace std;

// ------------------------------------------------------------
// 常数与物理定义（保持原有）
// ------------------------------------------------------------
// double NA_Space_Info[20][3] = {
//     {2279.17,29.8566,103.754},{2286.49,29.1592,92.7602},{2291.71,29.3923,81.6338},{2294.79,30.5292,70.9874},
//     {2282.36,35.152,101.846},{2289.71,34.5906,92.3654},{2294.92,34.7789,82.8184},{2297.96,35.7006,73.549},
//     {2283.43,40.4758,100.486},{2290.78,40.0187,92.0872},{2295.99,40.1734,83.6566},{2299.02,40.9291,75.3959},
//     {2282.36,45.8209,99.4859},{2289.71,45.4477,91.8842},{2294.92,45.5757,84.2696},{2297.96,46.1976,76.7633},
//     {2279.17,51.1847,98.7372},{2286.49,50.8819,91.733},{2291.71,50.988,84.7269},{2294.79,51.4978,77.7919}
// };
const double beta_cm = 0.113;  // 实验室到 CM 的 Boost
const double theta_min = 26.0, theta_max = 54.0;   // 度
const double phi_min = 68.0, phi_max = 107.0;      // 度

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
    double sintheta = sqrt(1.0 - costheta*costheta);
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

double m1 = 0.93957;    // GeV
double m2 = 0.93957;
double mass_n = 0.93957;
double hbar = 0.1973269631; // GeV*fm/c
double alpha = 0.0072973525693;
double Euler_C = 0.57721566490153286;
double TwoPi = TMath::TwoPi();
double Light_V = 0.299792458;

double h_function(double eta){
    double h_value = -Euler_C-log(eta);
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
// 声明函数
// ------------------------------------------------------------
void MakeMomentumSpace_nn(const string& model, const string& gamma, float cent, int time, int seed);
void LL_nn_All(const string& model, const string& gamma, float cent, int time, TFile* outFile);

// ------------------------------------------------------------
// 主函数：遍历模型、gamma、b、t
// ------------------------------------------------------------
void LL_Generator_nn(int seed=0) {
    // 参数列表（与 Analyse.C 保持一致）
    vector<string> modelList = {"GEMINI"};
    // vector<string> gammaList = {"g05","g15","g20","LNS","SKRA","SQMC700"};
    vector<string> gammaList = {""};
    vector<double> bList = {4.16,5.63,7.49,9.52};
    vector<int> tList = {100,200,300,400,500,600,700,800,900,1000}; 

    // 对每个 (model, gamma) 组合，创建一个输出文件
    for (const auto& model : modelList) {
        for (const auto& gamma : gammaList) {

            TString outFileName = Form("../Result2_ImQMDCFnn/CF_%s_%s.root", model.c_str(), gamma.c_str());
            TFile* fout = new TFile(outFileName, "RECREATE");
            if (!fout || fout->IsZombie()) {
                cerr << "Cannot create " << outFileName << endl;
                continue;
            }
            cout << "Creating output file: " << outFileName << endl;

            // 内层循环：b 和 t
            for (double b : bList) {
                for (int t : tList) {
                    // 生成 TTree（包含角度筛选）
                    MakeMomentumSpace_nn(model, gamma, b, t, seed);
                    // 计算关联函数并写入 fout
                    LL_nn_All(model, gamma, b, t, fout);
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
// 生成 TTree（含角度筛选）
// ------------------------------------------------------------
void MakeMomentumSpace_nn(const string& model, const string& gamma, float cent, int time, int seed) {
    gRandom->SetSeed(4869 + seed);

    // 读取二维谱（由 Analyse.C 生成）
    TString diagFile = Form("../Result1_analysis/AllDiagnostic_%s_%s.root", model.c_str(), gamma.c_str());
    TFile *fQMD = new TFile(diagFile, "READ");
    if (!fQMD || fQMD->IsZombie()) {
        cerr << "Cannot open " << diagFile << endl;
        return;
    }
    TH2D *hPTY = (TH2D*)fQMD->Get(Form("hpty_n_b%.2f_t%d", (float)cent, time));
    if (!hPTY) {
        cerr << "Cannot find hpty_n_" << model << "_b" << cent << "_t" << time << " in " << diagFile << endl;
        return;
    }

    // 输出 TTree 文件（中间文件，按 model/gamma/b/t 存放）
    TString outDir = Form("../data2_p_space/%s_%s", model.c_str(), gamma.c_str());
    gSystem->mkdir(outDir, kTRUE);
    TFile *fout = new TFile(Form("%s/nnMomentum_b%.2f_t%d.root", outDir.Data(), cent, time), "RECREATE");
    TTree *tree = new TTree("nn_Momentum", "nn_Momentum");

    TVector3 k, beta;
    tree->Branch("k", &k);
    tree->Branch("beta", &beta);

    const int N_Bin = 16;
    const int N_count4Bin = 20000;
    TProfile *CF_count = new TProfile("CF_count", "", N_Bin, 0.004, 0.084);

    long long N = (long long)N_Bin * N_count4Bin * 50;
    TLorentzVector p1, p2;
    double y1, ptm1, y2, ptm2;



    for (long long iev=0; iev<N; ++iev) {
        if (iev % 1000000 == 0) cout << "generated " << iev << endl;

        // 从二维谱抽样 (y, pt/m)
        hPTY->GetRandom2(y1, ptm1);
        hPTY->GetRandom2(y2, ptm2);

        double pt1 = ptm1 * mass_n;
        double pt2 = ptm2 * mass_n;
        double phi1 = gRandom->Uniform(0, TwoPi);
        double phi2 = gRandom->Uniform(0, TwoPi);

        double mt1 = sqrt(mass_n*mass_n + pt1*pt1);
        double mt2 = sqrt(mass_n*mass_n + pt2*pt2);

        // 构造 CM 系四动量
        p1.SetPxPyPzE(pt1*cos(phi1), pt1*sin(phi1), mt1*sinh(y1), mt1*cosh(y1));
        p2.SetPxPyPzE(pt2*cos(phi2), pt2*sin(phi2), mt2*sinh(y2), mt2*cosh(y2));

        // ---- 角度筛选：转到实验室系 ----
        TLorentzVector p1_lab = p1;
        TLorentzVector p2_lab = p2;
        p1_lab.Boost(0, 0, -beta_cm);
        p2_lab.Boost(0, 0, -beta_cm);

        double theta1 = p1_lab.Theta() * TMath::RadToDeg();
        double phi1_lab = p1_lab.Phi() * TMath::RadToDeg();
        double theta2 = p2_lab.Theta() * TMath::RadToDeg();
        double phi2_lab = p2_lab.Phi() * TMath::RadToDeg();

        // 两个中子都必须满足角度条件
        // if (!(theta1 > theta_min && theta1 < theta_max && phi1_lab > phi_min && phi1_lab < phi_max)) continue;
        // if (!(theta2 > theta_min && theta2 < theta_max && phi2_lab > phi_min && phi2_lab < phi_max)) continue;

        // ---- 计算 pair CM ----
        beta = -(p1 + p2).BoostVector();
        TLorentzVector p1cm = p1;
        TLorentzVector p2cm = p2;
        p1cm.Boost(beta);
        p2cm.Boost(beta);
        k = 0.5 * (p1cm.Vect() - p2cm.Vect());

        double kstar = k.Mag();
        if (kstar < 0.004 || kstar > 0.084) continue;

        CF_count->Fill(kstar, 1);
        int count = CF_count->GetBinEntries(CF_count->FindBin(kstar));
        if (count > N_count4Bin) continue;

        tree->Fill();
    }
    cout << "MakeMomentumSpace_nn done: entries = " << tree->GetEntries() << endl;
    fout->cd();
    tree->Write();
    CF_count->Write();
    fout->Close();
    fQMD->Close();

}

// ------------------------------------------------------------
// 计算关联函数并写入指定输出文件
// ------------------------------------------------------------
void LL_nn_All(const string& model, const string& gamma, float cent, int time, TFile* outFile) {
    // 读取 TTree
    TString inFile = Form("../data2_p_space/%s_%s/nnMomentum_b%.2f_t%d.root", model.c_str(), gamma.c_str(), cent, time);
    TFile *fMom = new TFile(inFile, "READ");
    if (!fMom || fMom->IsZombie()) {
        cerr << "Cannot open " << inFile << endl;
        return;
    }
    TTree *MomentemTree = (TTree*)fMom->Get("nn_Momentum");
    if (!MomentemTree) {
        cerr << "No TTree nn_Momentum in " << inFile << endl;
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
    TH1D *hR = (TH1D*)fQMD->Get(Form("hR_nn_same_b%.2f_t%d", (float)cent, time));
    if (!hR) {
        cerr << "Cannot find hR_nn_same for b=" << cent << " t=" << time << " in " << diagFile << endl;
        return;
    }

    // 输出 TProfile 到 outFile
    outFile->cd();
    TString profName = Form("CF_nn_b%.2f_t%d", cent, time);
    TProfile *CF_LL = new TProfile(profName, "", 16, 4, 84);

    double f0 = 18.5;
    double d0 = 2.8;

    gRandom->SetSeed(4869);

    for (Long64_t n=0; n<nevent; ++n) {
        MomentemTree->GetEntry(n);
        double r_star = hR->GetRandom();
        double k_star = k->Mag() / hbar;
        complex<double> F_0 = 1.0 / complex<double>(1.0/f0 + 0.5*d0*k_star*k_star, -k_star);
        double cosTheta = gRandom->Uniform(-1,1);
        double k_r = k_star * r_star * cosTheta;
        double kr = k_star * r_star;

        complex<double> PlaneWave_1(cos(k_r), -sin(k_r));
        complex<double> PlaneWave_2(cos(k_r),  sin(k_r));

        double wei_0 = 1.0/8.0 * norm2( PlaneWave_1 + F_0 * complex<double>(cos(kr)/r_star, sin(kr)/r_star)
                                       + PlaneWave_2 + F_0 * complex<double>(cos(kr)/r_star, sin(kr)/r_star) );
        double wei_1 = 3.0/8.0 * norm2( PlaneWave_1 - PlaneWave_2 );

        if (r_star < 1.0) {
            wei_0 = 1.0/8.0 * norm2( PlaneWave_1 + PlaneWave_2 );
            wei_1 = 3.0/8.0 * norm2( PlaneWave_1 - PlaneWave_2 );
        }

        double wei = wei_0 + wei_1;
        CF_LL->Fill(k->Mag()*1000.0, wei);
    }

    CF_LL->Write();
    fMom->Close();
    fQMD->Close();
    cout << "LL_nn_All done for b=" << cent << " t=" << time << endl;
}