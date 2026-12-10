// #include "TFile.h"
// #include "TProfile.h"
// #include "TCanvas.h"
// #include "TLegend.h"
// #include "TStyle.h"
// #include "TLatex.h"
// #include "TString.h"
// #include <iostream>
// #include <vector>
// #include <map>
// #include <set>
// #include <algorithm>

// using namespace std;

// // 解析直方图名称，提取 b 和 t
// bool ParseProfileName(const string& name, double& b, int& t) {
//     // 先查找 "b" 和 "_t"
//     size_t pos_b = name.find("_b");
//     size_t pos_t = name.find("_t");
//     if (pos_b == string::npos || pos_t == string::npos) return false;
//     string b_str = name.substr(pos_b + 2, pos_t - pos_b - 2);
//     string t_str = name.substr(pos_t + 2);
//     // 转换
//     char* end;
//     b = strtod(b_str.c_str(), &end);
//     t = atoi(t_str.c_str());
//     return true;
// }

// void Draw_CF_nn() {
//     gStyle->SetOptStat(0);

//     // 设置输入和输出目录
//     TString inDir = "../Result2_ImQMDCFnn/";   // 存放 CF_*.root 的目录
//     TString outDir = "../Result2_ImQMDCFnn/";
//     gSystem->mkdir(outDir, kTRUE);

//     // 扫描目录下的所有 CF_*.root 文件
//     void* dirp = gSystem->OpenDirectory(inDir);
//     if (!dirp) {
//         cerr << "Cannot open directory: " << inDir << endl;
//         return;
//     }
//     vector<TString> fileList;
//     const char* entry;
//     while ((entry = gSystem->GetDirEntry(dirp))) {
//         TString fname = entry;
//         if (fname.BeginsWith("CF_") && fname.EndsWith(".root")) {
//             fileList.push_back(fname);
//         }
//     }
//     gSystem->FreeDirectory(dirp);

//     if (fileList.empty()) {
//         cout << "No CF_*.root files found in " << inDir << endl;
//         return;
//     }

//     // 对每个文件进行处理
//     for (const auto& fileName : fileList) {
//         TString fullPath = inDir + fileName;
//         TFile *fin = TFile::Open(fullPath, "READ");
//         if (!fin || fin->IsZombie()) {
//             cerr << "Cannot open " << fullPath << endl;
//             continue;
//         }
//         cout << "Processing " << fileName << endl;

//         // 获取所有 TProfile 对象
//         TList *keys = fin->GetListOfKeys();
//         if (!keys) {
//             fin->Close();
//             continue;
//         }

//         // 存储所有 (b, t) -> TProfile*
//         map<pair<double, int>, TProfile*> profileMap;
//         TIter it(keys);
//         TKey *key;
//         while ((key = (TKey*)it())) {
//             string className = key->GetClassName();
//             if (className != "TProfile") continue;
//             string name = key->GetName();
//             // if (name.find("CF_nn_") != 0 && name.find("CF_nn_") != 0) continue;
//             if (name.find("CF_nn_") != 0) continue;

//             double b;
//             int t;
//             if (!ParseProfileName(name, b, t)) {
//                 cout << "Skip unrecognized profile: " << name << endl;
//                 continue;
//             }
//             TProfile *h = (TProfile*)fin->Get(name.c_str());
//             if (h) {
//                 // 克隆一份以便写入新的 ROOT 文件（避免原文件依赖）
//                 TProfile *hclone = (TProfile*)h->Clone();
//                 hclone->SetDirectory(0);
//                 profileMap[make_pair(b, t)] = hclone;
//             }
//         }

//         if (profileMap.empty()) {
//             cout << "No valid TProfiles found in " << fileName << endl;
//             fin->Close();
//             continue;
//         }

//         // 获取所有 b 和 t 的列表
//         set<double> bSet;
//         set<int> tSet;
//         for (auto& kv : profileMap) {
//             bSet.insert(kv.first.first);
//             tSet.insert(kv.first.second);
//         }
//         vector<double> bList(bSet.begin(), bSet.end());
//         vector<int> tList(tSet.begin(), tSet.end());
//         sort(bList.begin(), bList.end());
//         sort(tList.begin(), tList.end());

//         // 创建输出 ROOT 文件（与原始文件同目录，命名加 Draw_ 前缀）
//         TString outRootName = outDir + "Draw_" + fileName;
//         TFile *fout = new TFile(outRootName, "RECREATE");
//         if (!fout || fout->IsZombie()) {
//             cerr << "Cannot create " << outRootName << endl;
//             fin->Close();
//             continue;
//         }

//         // 对每个 t 绘制一张图
//         for (int t : tList) {
//             TString canvasName = Form("c_t%d", t);
//             TCanvas *c = new TCanvas(canvasName, Form("t = %d fm/c", t), 800, 600);
//             c->SetGrid();

//             TLegend *leg = new TLegend(0.60, 0.60, 0.88, 0.88);
//             leg->SetBorderSize(0);

//             bool first = true;
//             int idx = 0;
//             // 按 b 升序绘制
//             for (double b : bList) {
//                 auto it = profileMap.find(make_pair(b, t));
//                 if (it == profileMap.end()) continue;
//                 TProfile *h = it->second;
//                 // 设置样式
//                 h->SetLineColor(idx + 1);
//                 h->SetMarkerColor(idx + 1);
//                 h->SetMarkerStyle(20 + idx);
//                 h->SetLineWidth(2);
//                 h->GetXaxis()->SetTitle("q (MeV/c)");
//                 h->GetYaxis()->SetTitle("C(q)");
//                 h->SetTitle("");

//                 double ymin = 1e9, ymax = -1e9;
//                 for (auto& kv : profileMap) {
//                     if (kv.first.second != t) continue; // 只针对当前 t
//                     TProfile *h = kv.second;
//                     for (int i = 1; i <= h->GetNbinsX(); ++i) {
//                         double val = h->GetBinContent(i);
//                         if (val < ymin) ymin = val;
//                         if (val > ymax) ymax = val;
//                     }
//                 }
//                 // 在第一次绘制后应用范围
//                 if (first) {
//                     h->Draw();
//                     h->GetYaxis()->SetRangeUser(ymin - 0.1*(ymax-ymin), ymax + 0.1*(ymax-ymin));
//                     first = false;
//                 } else {
//                     h->Draw("same");
//                 }
//                 leg->AddEntry(h, Form("b = %.1f fm", b), "lp");
//                 ++idx;
//             }

//             if (first) {
//                 // 如果没有绘制任何曲线，删除画布
//                 delete c;
//                 continue;
//             }

//             leg->Draw("same");

//             // 标注 t
//             TLatex *text = new TLatex();
//             text->SetNDC();
//             text->SetTextFont(42);
//             text->SetTextSize(0.045);
//             text->DrawLatex(0.15, 0.82, Form("t = %d fm/c", t));

//             // 写入 ROOT 文件
//             fout->cd();
//             c->Write();

//             delete c;
//             delete leg;
//             delete text;
//         }

//         fout->Close();
//         delete fout;
//         fin->Close();
//         delete fin;

//         cout << "Saved to " << outRootName << endl;
//     }

//     cout << "All done." << endl;
// }

#include "TFile.h"
#include "TProfile.h"
#include "TCanvas.h"
#include "TLegend.h"
#include "TStyle.h"
#include "TLatex.h"
#include "TString.h"
#include <iostream>
#include <vector>
#include <map>
#include <set>
#include <algorithm>

using namespace std;

// 解析直方图名称，提取 b 和 t
bool ParseProfileName(const string& name, double& b, int& t) {
    // 先查找 "b" 和 "_t"
    size_t pos_b = name.find("_b");
    size_t pos_t = name.find("_t");
    if (pos_b == string::npos || pos_t == string::npos) return false;
    string b_str = name.substr(pos_b + 2, pos_t - pos_b - 2);
    string t_str = name.substr(pos_t + 2);
    // 转换
    char* end;
    b = strtod(b_str.c_str(), &end);
    t = atoi(t_str.c_str());
    return true;
}

void Draw_CF_nn() {
    gStyle->SetOptStat(0);

    // 设置输入和输出目录
    TString inDir = "../Result2_ImQMDCFnn/";   // 存放 CF_*.root 的目录
    TString outDir = "../Result2_ImQMDCFnn/";
    gSystem->mkdir(outDir, kTRUE);

    // 扫描目录下的所有 CF_*.root 文件
    void* dirp = gSystem->OpenDirectory(inDir);
    if (!dirp) {
        cerr << "Cannot open directory: " << inDir << endl;
        return;
    }
    vector<TString> fileList;
    const char* entry;
    while ((entry = gSystem->GetDirEntry(dirp))) {
        TString fname = entry;
        if (fname.BeginsWith("CF_") && fname.EndsWith(".root")) {
            fileList.push_back(fname);
        }
    }
    gSystem->FreeDirectory(dirp);

    if (fileList.empty()) {
        cout << "No CF_*.root files found in " << inDir << endl;
        return;
    }

    // 对每个文件进行处理
    for (const auto& fileName : fileList) {
        TString fullPath = inDir + fileName;
        TFile *fin = TFile::Open(fullPath, "READ");
        if (!fin || fin->IsZombie()) {
            cerr << "Cannot open " << fullPath << endl;
            continue;
        }
        cout << "Processing " << fileName << endl;

        // 获取所有 TProfile 对象
        TList *keys = fin->GetListOfKeys();
        if (!keys) {
            fin->Close();
            continue;
        }

        // 存储所有 (b, t) -> TProfile*
        map<pair<double, int>, TProfile*> profileMap;
        TIter it(keys);
        TKey *key;
        while ((key = (TKey*)it())) {
            string className = key->GetClassName();
            if (className != "TProfile") continue;
            string name = key->GetName();
            if (name.find("CF_nn_") != 0) continue;

            double b;
            int t;
            if (!ParseProfileName(name, b, t)) {
                cout << "Skip unrecognized profile: " << name << endl;
                continue;
            }
            TProfile *h = (TProfile*)fin->Get(name.c_str());
            if (h) {
                // 克隆一份以便写入新的 ROOT 文件（避免原文件依赖）
                TProfile *hclone = (TProfile*)h->Clone();
                hclone->SetDirectory(0);
                profileMap[make_pair(b, t)] = hclone;
            }
        }

        if (profileMap.empty()) {
            cout << "No valid TProfiles found in " << fileName << endl;
            fin->Close();
            continue;
        }

        // 获取所有 b 和 t 的列表
        set<double> bSet;
        set<int> tSet;
        for (auto& kv : profileMap) {
            bSet.insert(kv.first.first);
            tSet.insert(kv.first.second);
        }
        vector<double> bList(bSet.begin(), bSet.end());
        vector<int> tList(tSet.begin(), tSet.end());
        sort(bList.begin(), bList.end());
        sort(tList.begin(), tList.end());

        // 创建输出 ROOT 文件（与原始文件同目录，命名加 Draw_ 前缀）
        TString outRootName = outDir + "Draw_" + fileName;
        TFile *fout = new TFile(outRootName, "RECREATE");
        if (!fout || fout->IsZombie()) {
            cerr << "Cannot create " << outRootName << endl;
            fin->Close();
            continue;
        }

        // 对每个 t 绘制一张图
        for (int t : tList) {
            TString canvasName = Form("c_t%d", t);
            TCanvas *c = new TCanvas(canvasName, Form("t = %d fm/c", t), 800, 600);
            // 不再画网格
            // c->SetGrid();   // 已注释

            TLegend *leg = new TLegend(0.60, 0.60, 0.88, 0.88);
            leg->SetBorderSize(0);

            bool first = true;
            int idx = 0;
            // 按 b 升序绘制
            for (double b : bList) {
                auto it = profileMap.find(make_pair(b, t));
                if (it == profileMap.end()) continue;
                TProfile *h = it->second;
                // 设置样式
                h->SetLineColor(idx + 1);
                h->SetMarkerColor(idx + 1);
                h->SetMarkerStyle(20 + idx);
                h->SetLineWidth(2);
                h->GetXaxis()->SetTitle("q (MeV/c)");
                h->GetYaxis()->SetTitle("C(q)");
                h->SetTitle("");

                // 计算全局 y 范围（第一次循环完成）
                // 由于我们只画线，仍需要范围，这里保持原计算逻辑
                if (first) {
                    double ymin = 1e9, ymax = -1e9;
                    for (auto& kv : profileMap) {
                        if (kv.first.second != t) continue;
                        TProfile *hp = kv.second;
                        for (int i = 1; i <= hp->GetNbinsX(); ++i) {
                            double val = hp->GetBinContent(i);
                            if (val < ymin) ymin = val;
                            if (val > ymax) ymax = val;
                        }
                    }
                    // 第一次绘制（使用 "L" 只画线，无误差条）
                    h->Draw("L");
                    h->GetYaxis()->SetRangeUser(ymin - 0.1*(ymax-ymin), ymax + 0.1*(ymax-ymin));
                    first = false;
                } else {
                    // 后续绘制同样使用 "L same"
                    h->Draw("L same");
                }
                double cent = b * b/144*100;
                leg->AddEntry(h, Form("%.0f %%",cent), "l");  // 图例线型
                ++idx;
            }

            if (first) {
                // 如果没有绘制任何曲线，删除画布
                delete c;
                continue;
            }

            leg->Draw("same");

            // 标注 t
            TLatex *text = new TLatex();
            text->SetNDC();
            text->SetTextFont(42);
            text->SetTextSize(0.045);
            text->DrawLatex(0.15, 0.82, Form("t = %d fm/c", t));

            // 写入 ROOT 文件
            fout->cd();
            c->Write();

            delete c;
            delete leg;
            delete text;
        }

        fout->Close();
        delete fout;
        fin->Close();
        delete fin;

        cout << "Saved to " << outRootName << endl;
    }

    cout << "All done." << endl;
}