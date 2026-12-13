/********************************************************************************
 *    Copyright (C) 2014 GSI Helmholtzzentrum fuer Schwerionenforschung GmbH    *
 *                                                                              *
 *              This software is distributed under the terms of the             *
 *              GNU Lesser General Public Licence (LGPL) version 3,             *
 *                  copied verbatim in the file "LICENSE"                       *
 ********************************************************************************/

/** Configuration macro for setting common cuts and processes for G3, G4 and Fluka (M. Al-Turany 27.03.2008)
    specific cuts and processes to g3 or g4 should be set in the g3Config.C, g4Config.C or flConfig.C

*/

void SetCuts()
{
  cout << "SetCuts Macro: Setting Processes.." <<endl;
   
  // ------>>>> IMPORTANT!!!!
  // For a correct comparison between GEANE and MC (pull distributions) 
  // or for a simulation without the generation of secondary particles:
  // 1. set LOSS = 2, DRAY = 0, BREM = 1
  // 2. set the following cut values: CUTGAM, CUTELE, CUTNEU, CUTHAD, CUTMUO = 1 MeV or less
  //                                  BCUTE, BCUTM, DCUTE, DCUTM, PPCUTM = 10 TeV
  // (For an explanation of the chosen values, please refer to the GEANT User's Guide
  // or to message #5362 in the PandaRoot Forum >> Monte Carlo Engines >> g3Config.C thread)
  // 
  // The default settings refer to a complete simulation which generates and follows also the secondary particles.


  gMC->SetProcess("PAIR",1); /** pair production*/
  gMC->SetProcess("COMP",1); /**Compton scattering*/
  gMC->SetProcess("PHOT",1); /** photo electric effect */
  gMC->SetProcess("PFIS",0); /**photofission*/
  gMC->SetProcess("DRAY",1); /**delta-ray*/
  gMC->SetProcess("ANNI",1); /**annihilation*/
  gMC->SetProcess("BREM",1); /**bremsstrahlung*/
  gMC->SetProcess("HADR",1); /**hadronic process*/
  gMC->SetProcess("MUNU",1); /**muon nuclear interaction*/
  gMC->SetProcess("DCAY",1); /**decay*/
  gMC->SetProcess("LOSS",1); /**energy loss*/
  gMC->SetProcess("MULS",1); /**multiple scattering*/

  Double_t cutEM  = 1.0E-5;       // GeV --> 10 keV (well below 100 keV gamma/Si/plastic thresholds)
  Double_t cutHad = 1.0E-5;       // GeV --> 10 keV (track low-energy recoil protons/ions explicitly)
  Double_t cutNeu = 1.0E-9;       // GeV --> 1 eV (preserve QGSP_BIC_HP low-energy neutron transport)
  Double_t tofmax = 1.E10;        // seconds
  cout << "SetCuts Macro: Setting cuts (EM/Had=10 keV, Neu=1 eV).." << endl;

  gMC->SetCut("CUTGAM",cutEM);  /** gammas (GeV)*/
  gMC->SetCut("CUTELE",cutEM);  /** electrons (GeV)*/
  gMC->SetCut("CUTNEU",cutNeu); /** neutral hadrons (GeV)*/
  gMC->SetCut("CUTHAD",cutHad); /** charged hadrons (GeV)*/
  gMC->SetCut("CUTMUO",cutHad); /** muons (GeV)*/
  gMC->SetCut("BCUTE",cutEM);   /** electron bremsstrahlung (GeV)*/
  gMC->SetCut("BCUTM",cutHad);  /** muon and hadron bremsstrahlung(GeV)*/
  gMC->SetCut("DCUTE",cutEM);   /** delta-rays by electrons (GeV)*/
  gMC->SetCut("DCUTM",cutHad);  /** delta-rays by muons (GeV)*/
  gMC->SetCut("PPCUTM",cutHad); /** direct pair production by muons (GeV)*/
  gMC->SetCut("TOFMAX",tofmax); /**time of flight cut in seconds*/
  
   
}
