//============================================================
// gemini_bridge.cpp  v2 (2026.11, watchdog版)
//
// 功能: 读取 FRAGQMD_gem 产生的 geminiin.dat（ImQMD 热碎片清单），
//       调用 GEMINI++ 做二次级联衰变，输出与 participant.dat 完全
//       同格式的 .dat 文件（enpg 端 BuildRootTree.C 可直接处理）。
//
// v2 关键改进 —— 看门狗子进程:
//   GEMINI++ 内部存在若干对特定 (Z,A,E*,自旋路径) 组合不终止的
//   循环（已确认: S2Loop 自旋扫描, gdb 取证, 已加循环级守卫;
//   但无法排除其它类似循环）。为此每个碎片的衰变在 fork 出的
//   子进程中执行, 父进程限时(默认60s)回收:
//     - 正常完成 -> 经管道回传产物清单
//     - 超时/崩溃 -> 该碎片原样直通(团簇行), 计数 nWatchdog
//   这样对 GEMINI 内部任何形式的死循环/崩溃都免疫, 生产流水线
//   不会再被单个事件卡死。
//
// 输入格式 (geminiin.dat v2, FRAGQMD_gem 输出):
//   事件头: NEV0 0 0 0 0 xcPT ycPT zcPT xcP ycP zcP xcT ycT zcT   (5I6,9f12.6)
//   碎片行: Z N px/A py/A pz/A E* x y z 0 0 0 0 bimp nev0
//           (2I6,X,4f16.4,3f12.6,5f8.2,I12)  bimp=真实逐事件b[fm]
//   兼容 v1 (12列, 无位置, bimp=块标签)
//   结束行: 12个0 (12I3)
//
// 输出格式 (participant.dat 兼容):
//   事件头: NEV K1 K2 K3 K4 xcPT ycPT zcPT xcP ycP zcP xcT ycT zcT (5I6,9f12.6)
//   粒子行: x y z px py pz tag co_num                               (6F12.6,2I6)
//           单位: [fm], [GeV/c]
//           tag: +1质子 / -1中子 / Z+100团簇信息行(BuildRootTree跳过)
//           co_num: 0=直通核子; >0=衰变产物(=母碎片A)或团簇(=其A)
//   边车:  <out>.bmap  每事件一行 "事件号 b[fm]"
//
// 物理约定:
//   - A=1 自由核子直通; A≥2且Z>0且E*>Emin -> GEMINI衰变
//   - 自旋 J ∈ [0,Jmax] 均匀抽样, 方向随机
//   - 碎片平动速度 v[cm/ns] = p[MeV/c]*30/(A*931.5) (非相对论,与GEMINI一致)
//   - Z=0纯中子团簇 / Z>A / E*<=Emin / 子进程超时或衰变中止: 原样直通
//
// 用法:
//   gemini_bridge <geminiin.dat> <out.dat> [Emin=0.5] [Jmax=12] [maxEv=0]
//============================================================
#include "CNucleus.h"
#include "CRandom.h"

#include <iostream>
#include <fstream>
#include <sstream>
#include <iomanip>
#include <vector>
#include <cmath>
#include <cstdlib>
#include <cstring>

#include <unistd.h>
#include <sys/wait.h>
#include <fcntl.h>

using namespace std;

static const double MNUC   = 931.5016;   // MeV, 核子质量
static const double CLIGHT = 30.0;       // cm/ns, GEMINI 内部光速约定
static const int    WATCHDOG_SEC = 60;   // 单碎片衰变看门狗时限(秒)

struct Frag
{
  int    Z, N;
  double pxn, pyn, pzn;   // 每核子动量 [MeV/c, lab]
  double Estar;           // [MeV]
  double x, y, z;         // [fm]
  double bimp;
  long   ev;
};

static void tokenize(const string& line, vector<string>& out)
{
  out.clear();
  istringstream ss(line);
  string t;
  while (ss >> t) out.push_back(t);
}

static double urand() { return (double)rand() / ((double)RAND_MAX + 1.0); }

struct ProdRec { int Z, A; double px, py, pz; };  // MeV/c

//============================================================
int main(int argc, char** argv)
{
  if (argc < 3) {
    cerr << "Usage: " << argv[0]
         << " <geminiin.dat> <out.dat> [Emin_MeV=0.5] [Jmax=12] [maxEvents=0]"
         << endl;
    return 1;
  }
  const char* infile  = argv[1];
  const char* outfile = argv[2];
  double Emin  = (argc > 3) ? atof(argv[3]) : 0.5;   // MeV
  double Jmax  = (argc > 4) ? atof(argv[4]) : 12.0;  // hbar
  long   maxEv = (argc > 5) ? atol(argv[5]) : 0;     // 0 = 全部事件
  srand(4869);

  ifstream fin(infile);
  if (!fin) { cerr << "cannot open " << infile << endl; return 1; }
  ofstream fout(outfile);
  if (!fout) { cerr << "cannot create " << outfile << endl; return 1; }
  ofstream fbmap((string(outfile) + ".bmap").c_str());

  vector<string> cols;
  vector<Frag>   cur;
  double comPT[3] = {0,0,0}, comP[3] = {0,0,0}, comT[3] = {0,0,0};
  bool   evOpen  = false;
  long   nEvOut = 0, nFragDecay = 0, nFragPass = 0, nAbort = 0, nWatchdog = 0;
  long   nPartsOut = 0;

  // ---- 处理并写出一个事件 ----
  auto flushEvent = [&]() {
    if (!evOpen) return;
    evOpen = false;
    if (maxEv > 0 && nEvOut >= maxEv) { cur.clear(); return; }
    ++nEvOut;

    ostringstream particles;
    long Kp = 0, Kn = 0, Kc = 0;
    double pin[3]  = {0,0,0};
    double pout[3] = {0,0,0};

    for (size_t i = 0; i < cur.size(); ++i) {
      const Frag& f = cur[i];
      int    A     = f.Z + f.N;
      double pxTot = f.pxn * A;      // MeV/c, lab
      double pyTot = f.pyn * A;
      double pzTot = f.pzn * A;
      pin[0] += pxTot; pin[1] += pyTot; pin[2] += pzTot;

      char buf[256];
      bool doDecay = (A > 1) && (f.Z > 0) && (f.Z <= A) && (f.Estar > Emin);

      if (!doDecay) {
        // ---------- 直通 ----------
        ++nFragPass;
        int tag, co;
        if (A == 1) {
          tag = (f.Z == 1) ? 1 : -1;
          co  = 0;
          if (tag == 1) ++Kp; else ++Kn;
        } else {
          tag = f.Z + 100;
          co  = A;
          ++Kc;
        }
        snprintf(buf, sizeof(buf),
                 "%12.6f%12.6f%12.6f%12.6f%12.6f%12.6f%6d%6d\n",
                 f.x, f.y, f.z,
                 pxTot/1000.0, pyTot/1000.0, pzTot/1000.0, tag, co);
        particles << buf;
        pout[0] += pxTot; pout[1] += pyTot; pout[2] += pzTot;
        continue;
      }

      // ---------- GEMINI++ 衰变 (子进程 + 看门狗) ----------
      ++nFragDecay;

      // 去关联: 让每个子进程继承不同的 GEMINI 随机数相位
      for (int k = 0; k < (int)((f.bimp*100.0 + f.Z*3.0 + (double)i)) % 13 + 1; ++k)
        CRandom::instance()->Rndm();

      int pfd[2];
      if (pipe(pfd) != 0) { cerr << "pipe() failed" << endl; return; }
      pid_t cpid = fork();
      if (cpid < 0) { cerr << "fork() failed" << endl; return; }

      if (cpid == 0) {
        // ================= 子进程: 衰变并把产物写进管道 =================
        close(pfd[0]);
        // 屏蔽 stdio, 防止 GEMINI 内部输出污染
        int devnull = open("/dev/null", O_WRONLY);
        if (devnull >= 0) { dup2(devnull, 1); dup2(devnull, 2); }

        CNucleus* CN = new CNucleus(f.Z, A);
        double J = Jmax * urand();
        CN->setCompoundNucleus((float)f.Estar, (float)J);
        double th = acos(1.0 - 2.0*urand());
        double ph = 2.0*M_PI*urand();
        CN->setSpinAxis(CAngle((float)th, (float)ph));
        double vx = pxTot*CLIGHT/(A*MNUC);
        double vy = pyTot*CLIGHT/(A*MNUC);
        double vz = pzTot*CLIGHT/(A*MNUC);
        CN->setVelocityCartesian((float)vx, (float)vy, (float)vz);

        CN->decay();

        if (CN->abortEvent) {
          dprintf(pfd[1], "ABORT\n");
        } else {
          CNucleus* prod = CN->getProducts(0);
          while (prod) {
            if (prod->iA >= 1) {
              float* mv = prod->getMomentumVector();  // MeV/c, lab
              dprintf(pfd[1], "%d %d %.6f %.6f %.6f\n",
                      prod->iZ, prod->iA, mv[0], mv[1], mv[2]);
            }
            prod = CN->getProducts();
          }
        }
        CN->reset();     // 清空静态产物列表(会delete产物对象)
        delete CN;
        _exit(0);        // 不触发父进程的 atexit/流flush
      }

      // ================= 父进程: 限时回收 =================
      close(pfd[1]);
      int status = 0;
      bool finished = false;
      for (int t = 0; t < WATCHDOG_SEC*100; ++t) {   // 10ms步进, 共60s
        pid_t w = waitpid(cpid, &status, WNOHANG);
        if (w == cpid) { finished = true; break; }
        usleep(10000);
      }
      if (!finished) {
        kill(cpid, SIGKILL);
        waitpid(cpid, &status, 0);
        ++nWatchdog;
      }

      // 读回产物清单
      vector<ProdRec> prods;
      bool childAbort = false;
      {
        char rbuf[65536];
        ssize_t n;
        string result;
        while ((n = read(pfd[0], rbuf, sizeof(rbuf))) > 0)
          result.append(rbuf, (size_t)n);
        close(pfd[0]);
        istringstream rs(result);
        string ln;
        while (getline(rs, ln)) {
          if (ln.compare(0, 5, "ABORT") == 0) { childAbort = true; break; }
          ProdRec pr;
          if (sscanf(ln.c_str(), "%d %d %lf %lf %lf",
                     &pr.Z, &pr.A, &pr.px, &pr.py, &pr.pz) == 5) {
            if (pr.A >= 1 && pr.Z >= 0 && pr.Z <= pr.A)
              prods.push_back(pr);
          }
        }
      }

      if (!finished || childAbort || prods.empty()) {
        // ---------- 衰变失败/超时: 原样直通 ----------
        if (!finished) ++nWatchdog; else ++nAbort;
        ++Kc;
        snprintf(buf, sizeof(buf),
                 "%12.6f%12.6f%12.6f%12.6f%12.6f%12.6f%6d%6d\n",
                 f.x, f.y, f.z,
                 pxTot/1000.0, pyTot/1000.0, pzTot/1000.0,
                 f.Z + 100, A);
        particles << buf;
        pout[0] += pxTot; pout[1] += pyTot; pout[2] += pzTot;
        continue;
      }

      // 正常衰变: 落盘产物
      // 产物位置: 最重产物(残核)留在母碎片质心; 其余产物在母碎片球内
      // (R = 1.2*A^(1/3) fm) 随机放置 —— 蒸发产物若全部继承质心,
      // 同母碎片产物对的 r*=0 会让 r* 分布 81% 堆在 <1 fm, LL 权重
      // 的三重态项在 kr->0 消失, CF 被压平到 ~0.6 (2026-11-19 缺陷已修)
      int iMax = 0;
      for (size_t p = 1; p < prods.size(); ++p)
        if (prods[p].A > prods[iMax].A) iMax = p;
      double Rfrag = 1.2 * cbrt((double)A);
      for (size_t p = 0; p < prods.size(); ++p) {
        const ProdRec& pr = prods[p];
        double px_ = f.x, py_ = f.y, pz_ = f.z;
        if ((int)p != iMax) {
          double ct = 1.0 - 2.0*urand();
          double st = sqrt(1.0 - ct*ct);
          double ph = 2.0*M_PI*urand();
          double rr = Rfrag * cbrt(urand());
          px_ = f.x + rr*st*cos(ph);
          py_ = f.y + rr*st*sin(ph);
          pz_ = f.z + rr*ct;
        }
        int tag, co;
        if (pr.A == 1 && pr.Z == 1)      { tag =  1;     co = A; ++Kp; }
        else if (pr.A == 1 && pr.Z == 0) { tag = -1;     co = A; ++Kn; }
        else                             { tag = pr.Z+100; co = pr.A; ++Kc; }
        snprintf(buf, sizeof(buf),
                 "%12.6f%12.6f%12.6f%12.6f%12.6f%12.6f%6d%6d\n",
                 px_, py_, pz_,
                 pr.px/1000.0, pr.py/1000.0, pr.pz/1000.0, tag, co);
        particles << buf;
        pout[0] += pr.px; pout[1] += pr.py; pout[2] += pr.pz;
      }
    }

    // ---- 事件头 (与 participant.dat 同布局: 5I6,9f12.6) ----
    fout << setw(6)  << nEvOut
         << setw(6)  << Kp << setw(6) << Kn
         << setw(6)  << Kc << setw(6) << (Kp+Kn+Kc)
         << fixed << setprecision(6)
         << setw(12) << comPT[0] << setw(12) << comPT[1] << setw(12) << comPT[2]
         << setw(12) << comP[0]  << setw(12) << comP[1]  << setw(12) << comP[2]
         << setw(12) << comT[0]  << setw(12) << comT[1]  << setw(12) << comT[2]
         << endl;
    fout << particles.str();
    if (fbmap) {
      double bev = cur.empty() ? 0.0 : cur[0].bimp;
      fbmap << nEvOut << " " << fixed << setprecision(3) << bev << endl;
    }
    nPartsOut += Kp + Kn + Kc;

    // ---- 动量守恒自检 (前5个事件) ----
    if (nEvOut <= 5) {
      double din  = sqrt(pin[0]*pin[0] + pin[1]*pin[1] + pin[2]*pin[2]);
      double dout = sqrt(pout[0]*pout[0] + pout[1]*pout[1] + pout[2]*pout[2]);
      cerr << "[check] ev" << nEvOut
           << " |p_in|=" << din << " MeV/c"
           << " |p_out|=" << dout
           << " dz=" << (pin[2]-pout[2]);
      if (din > 0) cerr << " (rel=" << fabs(din-dout)/din*100 << "%)";
      cerr << endl;
    }
    cur.clear();
  };

  // ---- 逐行解析 ----
  string line;
  while (getline(fin, line)) {
    tokenize(line, cols);
    if (cols.empty()) continue;

    if (cols.size() == 14) {              // 事件头
      flushEvent();
      comPT[0] = atof(cols[5].c_str());
      comPT[1] = atof(cols[6].c_str());
      comPT[2] = atof(cols[7].c_str());
      comP[0]  = atof(cols[8].c_str());
      comP[1]  = atof(cols[9].c_str());
      comP[2]  = atof(cols[10].c_str());
      comT[0]  = atof(cols[11].c_str());
      comT[1]  = atof(cols[12].c_str());
      comT[2]  = atof(cols[13].c_str());
      evOpen   = true;
      continue;
    }

    if (cols.size() == 12) {              // 结束行 或 v1数据行
      bool allZero = true;
      for (size_t i = 0; i < cols.size(); ++i)
        if (atof(cols[i].c_str()) != 0.0) { allZero = false; break; }
      if (allZero) { flushEvent(); continue; }
      Frag f;
      f.Z = atoi(cols[0].c_str());
      f.N = atoi(cols[1].c_str());
      f.pxn = atof(cols[2].c_str());
      f.pyn = atof(cols[3].c_str());
      f.pzn = atof(cols[4].c_str());
      f.Estar = atof(cols[5].c_str());
      f.x = f.y = f.z = 0.0;
      f.bimp = atof(cols[10].c_str());
      f.ev   = atol(cols[11].c_str());
      if (!evOpen) evOpen = true;
      cur.push_back(f);
      continue;
    }

    if (cols.size() == 15) {              // v2 数据行(带位置与真实b)
      Frag f;
      f.Z = atoi(cols[0].c_str());
      f.N = atoi(cols[1].c_str());
      f.pxn = atof(cols[2].c_str());
      f.pyn = atof(cols[3].c_str());
      f.pzn = atof(cols[4].c_str());
      f.Estar = atof(cols[5].c_str());
      f.x = atof(cols[6].c_str());
      f.y = atof(cols[7].c_str());
      f.z = atof(cols[8].c_str());
      f.bimp = atof(cols[13].c_str());
      f.ev   = atol(cols[14].c_str());
      if (!evOpen) evOpen = true;
      cur.push_back(f);
      continue;
    }
  }
  flushEvent();
  fin.close();
  fout.close();
  if (fbmap) fbmap.close();

  cout << "==== gemini_bridge 统计 ====" << endl;
  cout << "  输出事件数      : " << nEvOut << endl;
  cout << "  输出粒子总数    : " << nPartsOut << endl;
  cout << "  GEMINI衰变碎片  : " << nFragDecay << endl;
  cout << "  直通碎片/核子   : " << nFragPass << endl;
  cout << "  衰变中止(直通)  : " << nAbort << endl;
  cout << "  看门狗超时(直通): " << nWatchdog << endl;
  cout << "============================" << endl;
  return 0;
}
