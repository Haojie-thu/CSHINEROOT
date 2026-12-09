/********************************************************************************
 *    Copyright (C) 2014 GSI Helmholtzzentrum fuer Schwerionenforschung GmbH    *
 *                                                                              *
 *              This software is distributed under the terms of the             *
 *              GNU Lesser General Public Licence (LGPL) version 3,             *
 *                  copied verbatim in the file "LICENSE"                       *
 ********************************************************************************/

// -------------------------------------------------------------------------
// -----                    CshineCave  file                               -----
// -----                Created 26/03/14  by M. Al-Turany              -----
// -------------------------------------------------------------------------


#ifndef Cave_H
#define Cave_H

#include "FairModule.h"                 // for FairModule

#include "Rtypes.h"                     // for CshineCave::Class, ClassDef, etc

class CshineCave : public FairModule
{
  public:
    CshineCave(const char* name, const char* Title="Exp Cave");
    CshineCave();
    virtual ~CshineCave();
    virtual void ConstructGeometry();


  private:
    Double_t world[3];
    ClassDef(CshineCave,1) //PNDCaveSD
};

#endif //Cave_H

