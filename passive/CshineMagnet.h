/********************************************************************************
 *    Copyright (C) 2014 GSI Helmholtzzentrum fuer Schwerionenforschung GmbH    *
 *                                                                              *
 *              This software is distributed under the terms of the             *
 *              GNU Lesser General Public Licence (LGPL) version 3,             *
 *                  copied verbatim in the file "LICENSE"                       *
 ********************************************************************************/

// -------------------------------------------------------------------------
// -----                    CshineMagnet  file                               -----
// -----                Created 26/03/14  by M. Al-Turany              -----
// -------------------------------------------------------------------------


#ifndef MAGNET_H
#define MAGNET_H

#include "FairModule.h"                 // for FairModule
#include "Rtypes.h"                     // for CshineMagnet::Class, Bool_t, etc
#include <string>                       // for string

class CshineMagnet : public FairModule
{
  public:
    CshineMagnet(const char* name, const char* Title="MY Magnet");
    CshineMagnet();
    virtual ~CshineMagnet();
    void ConstructGeometry();
    ClassDef(CshineMagnet,1)

};

#endif //MAGNET_H

