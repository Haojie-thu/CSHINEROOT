// LL_Fit_TProfile_FS.C  (exp/nn 快慢双组分源拟合)
// ---------------------------------------------------------------------------
// 快慢双组分源拟合 nn 关联函数（TProfile 核矩阵），策略与 exp/pp 一致：
//   源：S(r) = lambda * S_G(r;Rc) + (1-lambda) * S_E(r;Rs)
//     C(k)  = lambda * C_G(k;Rc) + (1-lambda) * C_E(k;Rs)
//   待拟合参数：lambda、Rc、Rs。
//
// 读核矩阵文件里的两套一维核矩阵：CF_G_Rc_*（快/高斯）、CF_E_Rs_*（慢/指数）。
// 插值：节点 bin 值用 Catmull-Rom 三次插值；节点方差用线性插值。
// χ²  ：默认 (y-y_data)^2 / (σ_data^2 + σ_kernel^2)；可设 USE_KERNEL_ERROR=false 只用数据误差。
//
// 用法：LL_Fit_TProfile_FS("M5")
// 输出：把所有 tag 的结果追加到同一个文件 ./FitResults_FS_GEMINI_nn.txt，每行：
//        tag  lambda  lambda_err  Rc  Rc_err  Rs  Rs_err  chi2
// ---------------------------------------------------------------------------

#include "TMinuit.h"
#include <fstream>
#include <iomanip>
#include <vector>
#include <cmath>
#include <algorithm>
#include <utility>
#include "TProfile.h"
#include "TFile.h"
#include "TH1D.h"
#include "TKey.h"
#include "TList.h"
#include "TString.h"
using namespace std;

// ---------- 数据直方图的 binning（nn 用 16 个 bin，4~84 MeV/c） ----------
const int    NBIN = 16;
const double KMIN = 4.0;
const double KMAX = 84.0;

// ---------- 拟合模式 ----------
const bool   FIX_LAMBDA = true;   // true = 固定 lambda
const double LAMBDA_FIX = 1.0;     // FIX_LAMBDA = true 时使用
const bool   FIX_RS     = true;   // true = 固定 Rs，仅拟合 lambda、Rc
const double RS_FIX     = 16.0;    // FIX_RS = true 时使用

// ---------- χ² 定义 ----------
// true : 分母 = σ_data^2 + σ_kernel^2（计入核矩阵蒙卡误差，偏保守）
// false: 分母 = σ_data^2（标准 χ²，χ²/ndf 可与 ndf 比较）
const bool   USE_KERNEL_ERROR = false;

// ---------- 初值粗扫描网格 ----------
const int NSEED_Lambda = 11;
const int NSEED_Rc     = 15;
const int NSEED_Rs     = 15;

TProfile* CF_LL;
TFile *file_allCF;
TH1D *h_CF_forFit;

// 节点核矩阵 bin 值与方差，展平为 [bin][node]
vector<vector<double> > Gval, Gvar, Eval, Evar;
// 节点起始值与步长（由核矩阵文件里的 key 自动确定）
double G0 = 0.0, Gstep = 1.0, E0 = 0.0, Estep = 1.0;

bool gPrintFcn = true;
bool gUseKernelError = USE_KERNEL_ERROR;

// ------------------------------------------------------------
// 均匀节点上的 Catmull-Rom 三次插值；pos 为节点下标（可为小数）
// ------------------------------------------------------------
double CubicInterp(const vector<double>& v, double pos) {
    int N = (int)v.size();
    int i = (int)floor(pos);
    double t = pos - i;
    if (i < 0) { i = 0; t = 0.0; }
    if (i > N - 2) { i = N - 2; t = 1.0; }

    double v0 = v[max(i - 1, 0)];
    double v1 = v[i];
    double v2 = v[i + 1];
    double v3 = v[min(i + 2, N - 1)];

    double a0 = v1;
    double a1 = 0.5*(-v0 + v2);
    double a2 = v0 - 2.5*v1 + 2.0*v2 - 0.5*v3;
    double a3 = -0.5*v0 + 1.5*v1 - 1.5*v2 + 0.5*v3;
    return a0 + a1*t + a2*t*t + a3*t*t*t;
}

// 线性插值（用于方差，避免三次插值的负过冲）
double LinInterp(const vector<double>& v, double pos) {
    int N = (int)v.size();
    int i = (int)floor(pos);
    double t = pos - i;
    if (i < 0) { i = 0; t = 0.0; }
    if (i > N - 2) { i = N - 2; t = 1.0; }
    return v[i]*(1.0 - t) + v[i + 1]*t;
}

// ------------------------------------------------------------
// 从核矩阵文件里按前缀收集节点（对数字格式不敏感）
// 名字形如 <prefix><数值>，如 CF_G_Rc_2.300 / CF_E_Rs_12.500
// ------------------------------------------------------------
bool CollectNodes(TFile* f, const char* prefix, vector<double>& nodes, vector<TProfile*>& profs) {
    nodes.clear(); profs.clear();
    TList* keys = f->GetListOfKeys();
    if (!keys) return false;
    TString pfx = prefix;
    for (int i = 0; i < keys->GetSize(); ++i) {
        TString nm = ((TKey*)keys->At(i))->GetName();
        if (!nm.BeginsWith(pfx)) continue;
        TString num = nm; num.ReplaceAll(pfx, "");
        double v = num.Atof();
        TProfile* p = (TProfile*)f->Get(nm);
        if (!p) continue;
        nodes.push_back(v);
        profs.push_back(p);
    }
    for (size_t a = 0; a < nodes.size(); ++a)
        for (size_t b = a + 1; b < nodes.size(); ++b)
            if (nodes[b] < nodes[a]) { swap(nodes[a], nodes[b]); swap(profs[a], profs[b]); }
    return nodes.size() >= 2;
}

// 试着用几种可能的前缀去找快/慢组分的节点
bool CollectG(TFile* f, vector<double>& nodes, vector<TProfile*>& profs) {
    return CollectNodes(f, "CF_G_Rc_",    nodes, profs)
        || CollectNodes(f, "CF_nn_G_Rc_", nodes, profs)
        || CollectNodes(f, "CF_pp_G_Rc_", nodes, profs);
}
bool CollectE(TFile* f, vector<double>& nodes, vector<TProfile*>& profs) {
    return CollectNodes(f, "CF_E_Rs_",    nodes, profs)
        || CollectNodes(f, "CF_E_Ts_",    nodes, profs)
        || CollectNodes(f, "CF_nn_E_Ts_", nodes, profs)
        || CollectNodes(f, "CF_nn_E_Rs_", nodes, profs)
        || CollectNodes(f, "CF_pp_E_Ts_", nodes, profs)
        || CollectNodes(f, "CF_pp_E_Rs_", nodes, profs);
}

void ListKeys(TFile* f) {
    TList* keys = f->GetListOfKeys();
    if (!keys) { cerr << "  (no keys)" << endl; return; }
    cerr << "  available keys in file:" << endl;
    for (int i = 0; i < keys->GetSize(); ++i)
        cerr << "    " << ((TKey*)keys->At(i))->GetName() << endl;
}

// ------------------------------------------------------------
// 由 (lambda, Rc, Rs) 构造 CF 并计算 chi2（数据误差 + 核矩阵误差）
// ------------------------------------------------------------
double EvalCF(double lambda, double Rc, double Rs, bool fillCF) {
    double posRc = (Rc - G0)/Gstep;
    double posRs = (Rs - E0)/Estep;

    int Nb = h_CF_forFit->GetNbinsX();
    double f = 0;
    for (int b = 1; b <= Nb; ++b) {
        double g = CubicInterp(Gval[b], posRc);
        double e = CubicInterp(Eval[b], posRs);
        double gvar = LinInterp(Gvar[b], posRc); if (gvar < 0) gvar = 0;
        double evar = LinInterp(Evar[b], posRs); if (evar < 0) evar = 0;

        double y = lambda*g + (1.0 - lambda)*e;
        double yvar = lambda*lambda*gvar + (1.0 - lambda)*(1.0 - lambda)*evar;
        if (fillCF) CF_LL->SetBinContent(b, y);

        double yd = h_CF_forFit->GetBinContent(b);
        double yderr = h_CF_forFit->GetBinError(b);
        double diff = y - yd;
        double denom = yderr*yderr + (gUseKernelError ? yvar : 0.0);
        if (denom <= 0.0) denom = 1e-30;
        f += diff*diff/denom;
    }
    return f;
}

void f0d0rG_fit_fcn_interpolation(int& npar, double* deriv, double& f, double par[], int flag) {
    f = EvalCF(par[0], par[1], par[2], true);
    if (gPrintFcn)
        cout << Form("\t lambda=%.6f,Rc=%.6f,Rs=%.6f,chi2=%.3f", par[0], par[1], par[2], f) << endl;
}

double CaculateChi2(double par[3]) {
    return EvalCF(par[0], par[1], par[2], true);
}

// 最佳点处 <sqrt(sigma_kernel^2)/sigma_data>，用于判断核误差是否显著
double MeanKernelOverData(double par[3]) {
    double lambda = par[0], Rc = par[1], Rs = par[2];
    double posRc = (Rc - G0)/Gstep;
    double posRs = (Rs - E0)/Estep;
    int Nb = h_CF_forFit->GetNbinsX();
    double sum = 0.0; int n = 0;
    for (int b = 1; b <= Nb; ++b) {
        double gvar = LinInterp(Gvar[b], posRc); if (gvar < 0) gvar = 0;
        double evar = LinInterp(Evar[b], posRs); if (evar < 0) evar = 0;
        double yvar = lambda*lambda*gvar + (1.0 - lambda)*(1.0 - lambda)*evar;
        double yderr = h_CF_forFit->GetBinError(b);
        if (yderr > 0) { sum += sqrt(yvar)/yderr; ++n; }
    }
    return (n > 0) ? sum/n : 0.0;
}

// ------------------------------------------------------------
// 主拟合函数
// ------------------------------------------------------------
void LL_Fit_TProfile_FS(const char* tag = "M5") {
    TString kernelFile = "./nnCF_LL/CF_LL_nn.root";   // 由 LL_Generator_Single.C 生成（与中心度无关的单份核矩阵）
    TString dataFile   = Form("./Data_GEMINI_nn/RealCF_allError_%s.root", tag);
    TString histName   = "Real_correlation";

    file_allCF = new TFile(kernelFile, "READ");
    if (!file_allCF || file_allCF->IsZombie()) {
        cout << "Error: cannot open kernel file " << kernelFile << endl;
        return;
    }
    TFile* CFFILE = new TFile(dataFile, "READ");
    if (!CFFILE || CFFILE->IsZombie()) {
        cout << "Error: cannot open data file " << dataFile << endl;
        delete file_allCF;
        return;
    }
    h_CF_forFit = (TH1D*)CFFILE->Get(histName);
    if (!h_CF_forFit) {
        cout << "Error: cannot get histogram " << histName << " from " << dataFile << endl;
        delete file_allCF;
        delete CFFILE;
        return;
    }
    int Nb = h_CF_forFit->GetNbinsX();

    // ---- 从核矩阵文件里取快、慢两套节点 ----
    vector<double> gNodes, eNodes;
    vector<TProfile*> gProfs, eProfs;
    bool okG = CollectG(file_allCF, gNodes, gProfs);
    bool okE = CollectE(file_allCF, eNodes, eProfs);
    if (!okG || !okE) {
        cout << "Error: missing kernel nodes in " << kernelFile
             << " (G_found=" << okG << ", E_found=" << okE << ")" << endl;
        ListKeys(file_allCF);
        delete file_allCF; delete CFFILE;
        return;
    }

    int NG = (int)gNodes.size(), NE = (int)eNodes.size();
    G0 = gNodes[0]; Gstep = gNodes[1] - gNodes[0];
    E0 = eNodes[0]; Estep = eNodes[1] - eNodes[0];
    double Rc_lo = gNodes.front(), Rc_hi = gNodes.back();
    double Rs_lo = eNodes.front(), Rs_hi = eNodes.back();

    Gval.assign(Nb + 1, vector<double>(NG, 0.0));
    Gvar.assign(Nb + 1, vector<double>(NG, 0.0));
    Eval.assign(Nb + 1, vector<double>(NE, 0.0));
    Evar.assign(Nb + 1, vector<double>(NE, 0.0));
    for (int j = 0; j < NG; ++j) for (int bn = 1; bn <= Nb; ++bn) {
        Gval[bn][j] = gProfs[j]->GetBinContent(bn);
        double e = gProfs[j]->GetBinError(bn); Gvar[bn][j] = e*e;
    }
    for (int j = 0; j < NE; ++j) for (int bn = 1; bn <= Nb; ++bn) {
        Eval[bn][j] = eProfs[j]->GetBinContent(bn);
        double e = eProfs[j]->GetBinError(bn); Evar[bn][j] = e*e;
    }

    CF_LL = new TProfile("CF_nn", "CF_nn", Nb,
                         h_CF_forFit->GetXaxis()->GetXmin(),
                         h_CF_forFit->GetXaxis()->GetXmax());

    // ---- 粗网格定初值 ----
    gPrintFcn = false;
    double bestL  = FIX_LAMBDA ? LAMBDA_FIX : 0.5;
    double bestRc = 0.5*(Rc_lo + Rc_hi);
    double bestRs = FIX_RS ? RS_FIX : 0.5*(Rs_lo + Rs_hi);
    double bestChi2 = 1e30;
    for (int il = 0; il < NSEED_Lambda; ++il) {
        double lam = FIX_LAMBDA ? LAMBDA_FIX : (double)il/(NSEED_Lambda - 1);
        for (int ir = 0; ir < NSEED_Rc; ++ir) {
            double rc = Rc_lo + (Rc_hi - Rc_lo)*ir/(NSEED_Rc - 1);
            for (int it = 0; it < NSEED_Rs; ++it) {
                double rs = FIX_RS ? RS_FIX : Rs_lo + (Rs_hi - Rs_lo)*it/(NSEED_Rs - 1);
                double p[3] = {lam, rc, rs};
                double c = CaculateChi2(p);
                if (c < bestChi2) { bestChi2 = c; bestL = lam; bestRc = rc; bestRs = rs; }
            }
        }
    }
    gPrintFcn = true;
    cout << "Grid seed: lambda=" << bestL << ", Rc=" << bestRc << ", Rs=" << bestRs
         << ", chi2=" << bestChi2 << endl;

    // ---- Minuit ----
    const int npar = 3;
    TMinuit minuit(npar);
    minuit.SetPrintLevel(-1);
    minuit.SetFCN(f0d0rG_fit_fcn_interpolation);

    minuit.DefineParameter(0, "lambda", bestL,  0.01, 0.0, 1.0);
    minuit.DefineParameter(1, "Rc",     bestRc, 0.01, Rc_lo, Rc_hi);
    minuit.DefineParameter(2, "Rs",     bestRs, 0.01, Rs_lo, Rs_hi);

    if (FIX_LAMBDA) minuit.FixParameter(0);
    if (FIX_RS)     minuit.FixParameter(2);

    minuit.SetErrorDef(1.0);          // 标准 1σ
    minuit.SetMaxIterations(2000);

    minuit.Migrad();
    minuit.Migrad();
    minuit.Migrad();
    minuit.mnhess();               // 精确误差矩阵（Δχ² = 1）

    Double_t fmin_stat, fedm, errdef;
    Int_t npari, nparx, istat;
    minuit.mnstat(fmin_stat, fedm, errdef, npari, nparx, istat);
    cout << "Minuit status: fmin=" << fmin_stat << ", EDM=" << fedm << ", istat=" << istat << endl;

    double lambda, lambda_err, Rc, Rc_err, Rs, Rs_err;
    minuit.GetParameter(0, lambda, lambda_err);
    minuit.GetParameter(1, Rc, Rc_err);
    minuit.GetParameter(2, Rs, Rs_err);

    cout << "----------------------------------------" << endl;
    cout << "Fit results for tag = " << tag << endl;
    cout << "lambda: " << lambda << " +/- " << lambda_err << endl;
    cout << "Rc:     " << Rc     << " +/- " << Rc_err << endl;
    cout << "Rs:     " << Rs     << " +/- " << Rs_err << endl;
    if (fabs(Rc - Rc_lo) < 1e-3 || fabs(Rc - Rc_hi) < 1e-3)
        cout << "WARNING: Rc sits on the fit boundary -- check the kernel range." << endl;

    double par[3] = {lambda, Rc, Rs};
    double minChi2 = CaculateChi2(par);

    // ---- χ² 诊断：data-only χ²、ndf、χ²/ndf、核误差占比 ----
    bool savedUse = gUseKernelError;
    gUseKernelError = false;
    double minChi2Data = CaculateChi2(par);
    gUseKernelError = savedUse;

    int nfree = 3;
    if (FIX_LAMBDA) --nfree;
    if (FIX_RS)     --nfree;
    int ndf = Nb - nfree;
    double meanRatio = MeanKernelOverData(par);

    cout << "----- Chi2 diagnostics -----" << endl;
    cout << Form("chi2 (data+kernel) = %.4f", minChi2) << endl;
    cout << Form("chi2 (data only)   = %.4f", minChi2Data) << endl;
    cout << "n_free = " << nfree << ", ndf = " << ndf << endl;
    if (ndf > 0) cout << Form("chi2_data/ndf = %.4f", minChi2Data/ndf) << endl;
    cout << Form("<sqrt(sigma_kernel^2)/sigma_data> = %.3f", meanRatio) << endl;
    cout << "----------------------------------------" << endl;

    // ---- Δχ² profile-likelihood 区间（对边界/简并稳健） ----
    gPrintFcn = false;
    const double dchi2 = 1.0;
    const char* pname[3] = {"lambda", "Rc", "Rs"};
    double p_lo[3] = {0.0, Rc_lo, Rs_lo};
    double p_hi[3] = {1.0, Rc_hi, Rs_hi};
    cout << "----- Profile-likelihood intervals (dchi2 = " << dchi2 << ") -----" << endl;
    for (int ip = 0; ip < 3; ++ip) {
        const int Ns = 400;
        double step = (p_hi[ip] - p_lo[ip]) / Ns;
        double cmin = 1e30;
        int imin = 0;
        for (int is = 0; is <= Ns; ++is) {
            double p[3] = {par[0], par[1], par[2]};
            p[ip] = p_lo[ip] + step*is;
            double c = CaculateChi2(p);
            if (c < cmin) { cmin = c; imin = is; }
        }
        int jlo = imin, jhi = imin;
        while (jlo - 1 >= 0) {
            double p[3] = {par[0], par[1], par[2]};
            p[ip] = p_lo[ip] + step*(jlo - 1);
            if (CaculateChi2(p) <= cmin + dchi2) jlo--; else break;
        }
        while (jhi + 1 <= Ns) {
            double p[3] = {par[0], par[1], par[2]};
            p[ip] = p_lo[ip] + step*(jhi + 1);
            if (CaculateChi2(p) <= cmin + dchi2) jhi++; else break;
        }
        double xlo = p_lo[ip] + step*jlo;
        double xhi = p_lo[ip] + step*jhi;
        cout << Form("  %-7s best=%8.4f  err(-/+)= %.4f / %.4f",
                     pname[ip], par[ip], par[ip] - xlo, xhi - par[ip]);
        if (jlo == 0) cout << "   [下界未闭合]";
        if (jhi == Ns) cout << "   [上界未闭合]";
        cout << endl;
    }
    CaculateChi2(par);      // 恢复最佳点
    gPrintFcn = true;

    cout << "Bin \t k* (MeV) \t Data \t\t Data_Err \t Fit" << endl;
    for (int i = 1; i <= Nb; i++) {
        cout << i << "\t" << h_CF_forFit->GetBinCenter(i) << "\t\t"
             << h_CF_forFit->GetBinContent(i) << "\t" << h_CF_forFit->GetBinError(i)
             << "\t" << CF_LL->GetBinContent(i) << endl;
    }

    // ---- 所有 tag 写进同一个结果文件（追加一行）----
    // tag  lambda  lambda_err  Rc  Rc_err  Rs  Rs_err  chi2
    ofstream fout("./FitResults_FS_GEMINI_nn.txt", ios::app);
    if (fout.is_open()) {
        fout << tag
             << "  " << fixed << setprecision(4) << lambda << "  " << lambda_err
             << "  " << Rc << "  " << Rc_err
             << "  " << Rs << "  " << Rs_err
             << "  " << minChi2
             << "  " << ndf << "  " << minChi2Data/ndf << endl;
        fout.close();
    } else {
        cout << "Warning: cannot open ./FitResults_FS_GEMINI_nn.txt for writing." << endl;
    }

    delete file_allCF;
    delete CFFILE;
}

void LL_Fit_TProfile_FS_GEMINI() {
  const char* bs[4] = {"b4.16","b5.63","b7.49","b9.52"};
  int ts[9] = {100,200,300,400,500,600,700,800,900};
  for (int ib = 0; ib < 4; ib++)
    for (int it = 0; it < 9; it++)
      LL_Fit_TProfile_FS(Form("%s_t%d", bs[ib], ts[it]));
  const char* cls[3] = {"closure_R3","closure_R4","closure_R5"};
  for (int i=0;i<3;i++) LL_Fit_TProfile_FS(cls[i]);
}
