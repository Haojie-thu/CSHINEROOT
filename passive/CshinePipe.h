/********************************************************************************
 *    Copyright (C) 2014 GSI Helmholtzzentrum fuer Schwerionenforschung GmbH    *
 *                                                                              *
 *              This software is distributed under the terms of the             *
 *              GNU Lesser General Public Licence (LGPL) version 3,             *
 *                  copied verbatim in the file "LICENSE"                       *
 ********************************************************************************/

// -------------------------------------------------------------------------
// -----                    CshinePipe file                                -----
// -----                Created by M. Al-Turany  June 2014             -----
// -------------------------------------------------------------------------

#ifndef PIPE_H
#define PIPE_H

#include "FairModule.h"

class CshinePipe : public FairModule {
  public:
    CshinePipe(const char * name, const char *Title="Cshine Pipe");
    CshinePipe();

    virtual ~CshinePipe();
    virtual void ConstructGeometry();
   
  ClassDef(CshinePipe,1) //CshinePIPE

};

#endif //PIPE_H

