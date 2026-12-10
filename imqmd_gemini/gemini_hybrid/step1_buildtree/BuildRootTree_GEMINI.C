#include <iostream>
#include <fstream>
#include <sstream>
#include <vector>
#include <string>
#include <algorithm>

#include "TFile.h"
#include "TTree.h"
#include "TLorentzVector.h"   // 新增，原代码可能未包含，但使用了TLorentzVector
#include "TMath.h"

using namespace std;

//====================================================
// 通过“识别行格式”读取participant文件
//
// 事件头 (新格式):
// number K1 K2 K3 K4  cm_x cm_y cm_z  proj_x proj_y proj_z  targ_x targ_y targ_z
//
// 粒子行:
// x y z px py pz tag co_num
//
// 不再依赖 K1+K2+K3+K4
// 因此即使事件头错误也不会错位
//====================================================

void BuildRootTree()
{
    //-----------------------------------------
    // 参数列表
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
    // double timeList[len_t] = {45,100,200,300}; 
    // TRC1=15; TRC2=20; TRC3=25; TRC4=30; TRC5=35; TRC6=40; TRC7=45; TRC8=100; TRC9=200; TRC10=300
    const double beta_cm = 0.113;

    //-----------------------------------------
    // 循环所有文件
    //-----------------------------------------

    for(int im=0; im<len_model; im++)
    {
        for(int ig=0; ig<len_g; ig++)
        {
            // double timeList[len_t];  // 改为在循环内定义，避免未初始化
            // if(gList[ig] == "gx") {
            //     for(int it=0; it<len_t; it++) timeList[it] = timeList1[it];
            // } else {
            //     for(int it=0; it<len_t; it++) timeList[it] = timeList2[it];
            // }

            for(int ib=0; ib<len_b; ib++)
            {
                for(int it=0; it<len_t; it++)
                {
                    //---------------------------------
                    // 输入文件
                    //---------------------------------
                    double bReal = atof(bList[ib].c_str());

                    string folder = Form(
                        "../data0_raw_ImQMDdata/%s",
                        modelList[im].c_str()
                    );

                    string infile = Form(
                        "%s/%s/b%.2f/Sn124Sn124-E25-b%.2f-TRC%d-participant.dat",
                        folder.c_str(),
                        gList[ig].c_str(),
                        bReal,
                        bReal,
                        it+1
                    );

                    ifstream fin(infile.c_str());

                    if(!fin.is_open())
                    {
                        cout << "Cannot open "
                            << infile << endl;
                        continue;
                    }

                    cout << "Reading "
                        << infile << endl;

                    //---------------------------------
                    // 输出ROOT文件
                    //---------------------------------
                    string outfolder = Form(
                        "../data1_RootData/%s/%s/b%.2f/",
                        modelList[im].c_str(),
                        gList[ig].c_str(),
                        bReal
                    );
                    gSystem->mkdir(outfolder.c_str(), kTRUE);

                    string outfile = Form(
                        "%s/Sn124Sn124_%s_b%.2f_t%.0f.root",
                        outfolder.c_str(),
                        modelList[im].c_str(),
                        bReal,
                        timeList[it]
                    );

                    TFile *fout =
                        new TFile(outfile.c_str(),"RECREATE");

                    TTree *tree =
                        new TTree("tree","event tree");

                    //---------------------------------
                    // proton branches
                    //---------------------------------
                    vector<float> *p_px = new vector<float>;
                    vector<float> *p_py = new vector<float>;
                    vector<float> *p_pz = new vector<float>;
                    vector<float> *p_E  = new vector<float>;

                    vector<float> *p_x  = new vector<float>;
                    vector<float> *p_y  = new vector<float>;
                    vector<float> *p_z  = new vector<float>;
                    vector<float> *p_theta_Lab = new vector<float>;

                    vector<int> *p_conum =
                        new vector<int>;

                    //---------------------------------
                    // neutron branches
                    //---------------------------------
                    vector<float> *n_px = new vector<float>;
                    vector<float> *n_py = new vector<float>;
                    vector<float> *n_pz = new vector<float>;
                    vector<float> *n_E  = new vector<float>;

                    vector<float> *n_x  = new vector<float>;
                    vector<float> *n_y  = new vector<float>;
                    vector<float> *n_z  = new vector<float>;

                    vector<float> *n_theta_Lab = new vector<float>;

                    vector<int> *n_conum =
                        new vector<int>;

                    //---------------------------------
                    // === 新增：质心坐标变量 ===
                    //---------------------------------
                    float cm_x=0, cm_y=0, cm_z=0;
                    float proj_x=0, proj_y=0, proj_z=0;
                    float targ_x=0, targ_y=0, targ_z=0;

                    //---------------------------------
                    // 建立branch
                    //---------------------------------
                    tree->Branch("p_px",&p_px);
                    tree->Branch("p_py",&p_py);
                    tree->Branch("p_pz",&p_pz);
                    tree->Branch("p_E" ,&p_E );

                    tree->Branch("p_x",&p_x);
                    tree->Branch("p_y",&p_y);
                    tree->Branch("p_z",&p_z);

                    tree->Branch("p_theta_Lab",&p_theta_Lab);

                    tree->Branch("p_conum",&p_conum);

                    tree->Branch("n_px",&n_px);
                    tree->Branch("n_py",&n_py);
                    tree->Branch("n_pz",&n_pz);
                    tree->Branch("n_E" ,&n_E );

                    tree->Branch("n_x",&n_x);
                    tree->Branch("n_y",&n_y);
                    tree->Branch("n_z",&n_z);

                    tree->Branch("n_theta_Lab",&n_theta_Lab);

                    tree->Branch("n_conum",&n_conum);

                    //=== 新增：质心分支 ===
                    tree->Branch("cm_x", &cm_x, "cm_x/F");
                    tree->Branch("cm_y", &cm_y, "cm_y/F");
                    tree->Branch("cm_z", &cm_z, "cm_z/F");
                    tree->Branch("proj_x", &proj_x, "proj_x/F");
                    tree->Branch("proj_y", &proj_y, "proj_y/F");
                    tree->Branch("proj_z", &proj_z, "proj_z/F");
                    tree->Branch("targ_x", &targ_x, "targ_x/F");
                    tree->Branch("targ_y", &targ_y, "targ_y/F");
                    tree->Branch("targ_z", &targ_z, "targ_z/F");

                    //---------------------------------
                    // 缓冲优化
                    //---------------------------------
                    tree->SetAutoFlush(1000);

                    //---------------------------------
                    // 质量
                    //---------------------------------
                    const double mass_p = 0.93827;
                    const double mass_n = 0.93957;

                    //---------------------------------
                    // 行读取
                    //---------------------------------
                    string line;

                    //---------------------------------
                    // 是否已有event
                    //---------------------------------
                    bool hasEvent = false;

                    //---------------------------------
                    // 逐行读取
                    //---------------------------------
                    while(getline(fin,line))
                    {
                        //---------------------------------
                        // 空行跳过
                        //---------------------------------
                        if(line.empty()) continue;

                        //---------------------------------
                        // stringstream解析
                        //---------------------------------
                        stringstream ss(line);

                        vector<string> cols;
                        string temp;

                        while(ss >> temp)
                        {
                            cols.push_back(temp);
                        }

                        //---------------------------------
                        // 事件头:
                        // 原格式5列，新格式14列（增加了9个质心值）
                        // 新格式判定：cols.size() >= 10 以避免误判（粒子行为8列）
                        //---------------------------------
                        if(cols.size() >= 10)   // 修改点1：改为 >= 10 支持新格式
                        {
                            //---------------------------------
                            // 保存上一event
                            //---------------------------------
                            if(hasEvent)
                            {
                                tree->Fill();

                                p_px->clear();
                                p_py->clear();
                                p_pz->clear();
                                p_E ->clear();

                                p_x->clear();
                                p_y->clear();
                                p_z->clear();

                                p_conum->clear();

                                n_px->clear();
                                n_py->clear();
                                n_pz->clear();
                                n_E ->clear();

                                n_x->clear();
                                n_y->clear();
                                n_z->clear();

                                n_conum->clear();
                                n_theta_Lab->clear();
                                p_theta_Lab->clear();
                            }

                            //=== 修改点2：读取质心坐标 ===
                            // cols[0]事件号，cols[1~4] K1~K4，忽略
                            // cols[5~7] 系统质心 x,y,z
                            // cols[8~10] 弹核质心 x,y,z
                            // cols[11~13] 靶核质心 x,y,z
                            cm_x   = atof(cols[5].c_str());
                            cm_y   = atof(cols[6].c_str());
                            cm_z   = atof(cols[7].c_str());
                            proj_x = atof(cols[8].c_str());
                            proj_y = atof(cols[9].c_str());
                            proj_z = atof(cols[10].c_str());
                            targ_x = atof(cols[11].c_str());
                            targ_y = atof(cols[12].c_str());
                            targ_z = atof(cols[13].c_str());

                            hasEvent = true;

                            continue;
                        }

                        //---------------------------------
                        // 粒子行:
                        // 8列
                        //---------------------------------
                        if(cols.size() == 8)
                        {
                            double x,y,z;
                            double px,py,pz;
                            int tag;
                            int co_num;

                            stringstream ps(line);

                            ps >> x >> y >> z
                            >> px >> py >> pz
                            >> tag >> co_num;

                            //---------------------------------
                            // 实验探测筛选(CSHINE):
                            //   中子: T 3.57~76.1 MeV (p 75~385 MeV/c)
                            //   质子: T <45 MeV (p <294 MeV/c)
                            // 在树构建层统一施加, 保证 GEMINI 与 1116
                            // 样本口径一致; 窗外粒子不入树
                            //---------------------------------
                            double pmag = sqrt(px*px+py*py+pz*pz)*1000.0;  // MeV/c
                            if (tag == 1) {
                                double Tp = sqrt(pmag*pmag + 938.27*938.27) - 938.27;
                                if (Tp >= 45.0 || pmag >= 294.0) continue;
                            } else if (tag == -1) {
                                double Tn = sqrt(pmag*pmag + 939.57*939.57) - 939.57;
                                if (Tn < 3.57 || Tn > 76.1 || pmag < 75.0 || pmag > 385.0) continue;
                            }

                            //---------------------------------
                            // proton
                            //---------------------------------
                            if(tag == 1)
                            {
                                TLorentzVector p1(px,py,pz,sqrt(px*px+
                                        py*py+
                                        pz*pz+
                                        mass_p*mass_p));
                                double theta = p1.Theta()*180/TMath::Pi();
                                
                                p_theta_Lab->push_back(theta);
                                p_px->push_back((float)px);
                                p_py->push_back((float)py);
                                p_pz->push_back((float)pz);

                                p_E->push_back(
                                    sqrt(px*px+
                                        py*py+
                                        pz*pz+
                                        mass_p*mass_p)
                                    );

                                p_x->push_back((float)x);
                                p_y->push_back((float)y);
                                p_z->push_back((float)z);

                                p_conum->push_back(co_num);
                            }

                            //---------------------------------
                            // neutron
                            //---------------------------------
                            else if(tag == -1)
                            {
                                TLorentzVector p1(px,py,pz,sqrt(px*px+
                                        py*py+
                                        pz*pz+
                                        mass_n*mass_n));  // 修正：中子应使用mass_n
                                double theta = p1.Theta()*180/TMath::Pi();
                                
                                n_theta_Lab->push_back(theta);
                                n_px->push_back((float)px);
                                n_py->push_back((float)py);
                                n_pz->push_back((float)pz);

                                n_E->push_back(
                                    sqrt(px*px+
                                        py*py+
                                        pz*pz+
                                        mass_n*mass_n)
                                    );
                                n_x->push_back((float)x);
                                n_y->push_back((float)y);
                                n_z->push_back((float)z);

                                n_conum->push_back(co_num);
                            }
                        }
                    }

                    //---------------------------------
                    // 保存最后一个event
                    //---------------------------------
                    if(hasEvent)
                    {
                        tree->Fill();
                    }

                    //---------------------------------
                    // 写文件
                    //---------------------------------
                    tree->Write();

                    fout->Close();
                    fin.close();

                    //---------------------------------
                    // delete
                    //---------------------------------
                    delete p_px;
                    delete p_py;
                    delete p_pz;
                    delete p_E;

                    delete p_x;
                    delete p_y;
                    delete p_z;

                    delete p_conum;

                    delete n_px;
                    delete n_py;
                    delete n_pz;
                    delete n_E;

                    delete n_x;
                    delete n_y;
                    delete n_z;

                    delete n_conum;

                    delete fout;

                    cout << "Saved -> "
                        << outfile << endl;
                }
            }
        }
    }

    cout << "All Finished!" << endl;
}