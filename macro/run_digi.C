// Run parameterized digitization for SSD, Gamma, Neutron, and T0/Multiplicity detectors.
// Optionally reads key-value resolution/threshold settings from par/digi_default.par.
#include <fstream>
#include <sstream>
#include <string>
#include <map>
#include <iostream>

void run_digi(TString inFile  = "build/test_sim.root",
              TString parFile = "build/test_par.root",
              TString outFile = "build/test_digi.root",
              TString digiCfg = "par/digi_default.par") {
  std::map<std::string, Double_t> cfg;
  std::ifstream fin(digiCfg.Data());
  if (fin.is_open()) {
    std::string line, key;
    Double_t val = 0.;
    while (std::getline(fin, line)) {
      if (line.empty() || line[0] == '#') continue;
      std::istringstream iss(line);
      if (iss >> key >> val) cfg[key] = val;
    }
    std::cout << "[INFO] Loaded " << cfg.size() << " digitizer parameters from " << digiCfg << std::endl;
  }
  auto get = [&](const std::string& k, Double_t def) {
    auto it = cfg.find(k);
    return (it != cfg.end()) ? it->second : def;
  };

  FairRunAna* run = new FairRunAna();
  FairFileSource* source = new FairFileSource(inFile);
  run->SetSource(source);
  run->SetSink(new FairRootFileSink(outFile));

  FairRuntimeDb* rtdb = run->GetRuntimeDb();
  FairParRootFileIo* parIn = new FairParRootFileIo();
  parIn->open(parFile.Data());
  rtdb->setFirstInput(parIn);

  CshineSsdDigitizer* ssdDigi = new CshineSsdDigitizer();
  ssdDigi->SetSiResolutionMeV(get("ssd.si_sigma_mev", 0.05));
  ssdDigi->SetCsIRelResolution(get("ssd.csi_rel_res", 0.02));
  ssdDigi->SetTimeResolutionNs(get("ssd.time_sigma_ns", 0.50));
  ssdDigi->SetSiThresholdMeV(get("ssd.si_thr_mev", 0.20));
  ssdDigi->SetCsIThresholdMeV(get("ssd.csi_thr_mev", 0.50));
  ssdDigi->SetSiMaxMeV(get("ssd.si_max_mev", 80.0));
  ssdDigi->SetCsIMaxMeV(get("ssd.csi_max_mev", 250.0));
  run->AddTask(ssdDigi);

  CshineGammaDigitizer* gammaDigi = new CshineGammaDigitizer();
  gammaDigi->SetEnergyResolution(get("gamma.res_stoch", 0.05), get("gamma.res_const", 0.015));
  gammaDigi->SetTimeResolutionNs(get("gamma.time_sigma_ns", 0.30));
  gammaDigi->SetThresholdMeV(get("gamma.thr_mev", 0.10));
  gammaDigi->SetVetoThresholdMeV(get("gamma.veto_thr_mev", 0.10));
  gammaDigi->SetVetoTimeResolutionNs(get("gamma.veto_time_sigma_ns", 0.40));
  run->AddTask(gammaDigi);

  CshineNeutronDigitizer* neutronDigi = new CshineNeutronDigitizer();
  neutronDigi->SetLightScale(get("neutron.light_scale", 1.0));
  neutronDigi->SetLightResolution(get("neutron.light_res_stoch", 0.08), get("neutron.light_res_const", 0.02));
  neutronDigi->SetTimeResolutionNs(get("neutron.time_sigma_ns", 0.40));
  neutronDigi->SetThresholdMeVee(get("neutron.thr_mevee", 0.10));
  neutronDigi->SetMaxLightMeVee(get("neutron.max_mevee", 40.0));
  neutronDigi->SetTimeWindowNs(get("neutron.tdc_min_ns", 0.0), get("neutron.tdc_max_ns", 200.0));
  run->AddTask(neutronDigi);

  CshineT0MultiDigitizer* t0multiDigi = new CshineT0MultiDigitizer();
  t0multiDigi->SetT0TimeResolutionNs(get("t0multi.t0_time_sigma_ns", 0.08));
  t0multiDigi->SetMultiTimeResolutionNs(get("t0multi.multi_time_sigma_ns", 0.25));
  t0multiDigi->SetT0ThresholdMeV(get("t0multi.t0_thr_mev", 0.10));
  t0multiDigi->SetMultiThresholdMeV(get("t0multi.multi_thr_mev", 0.20));
  run->AddTask(t0multiDigi);

  run->Init();
  run->Run(0, 0);
  std::cout << "[OK] Digitization finished -> " << outFile << std::endl;
}
