/********************************************************************************
 *    Copyright (C) 2014 GSI Helmholtzzentrum fuer Schwerionenforschung GmbH    *
 *                                                                              *
 *              This software is distributed under the terms of the             * 
 *              GNU Lesser General Public Licence (LGPL) version 3,             *  
 *                  copied verbatim in the file "LICENSE"                       *
 ********************************************************************************/
#include "CshineSsdGeo.h"
#include "FairGeoNode.h"

ClassImp(CshineSsdGeo)

// -----   Default constructor   -------------------------------------------
CshineSsdGeo::CshineSsdGeo()
  : FairGeoSet()
{
  // Constructor
  // fName has to be the name used in the geometry for all volumes.
  // If there is a mismatch the geometry cannot be build.
  fName="newdetector";
  maxSectors=0;
  maxModules=10;
}

// -------------------------------------------------------------------------

const char* CshineSsdGeo::getModuleName(Int_t m)
{
  /** Returns the module name of CshineSsd number m
      Setting CshineSsd here means that all modules names in the
      ASCII file should start with CshineSsd otherwise they will
      not be constructed
  */
  sprintf(modName,"CshineSsd%i",m+1);
  return modName;
}

const char* CshineSsdGeo::getEleName(Int_t m)
{
  /** Returns the element name of Det number m */
  sprintf(eleName,"CshineSsd%i",m+1);
  return eleName;
}
