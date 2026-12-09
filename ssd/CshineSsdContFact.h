/********************************************************************************
 *    Copyright (C) 2014 GSI Helmholtzzentrum fuer Schwerionenforschung GmbH    *
 *                                                                              *
 *              This software is distributed under the terms of the             * 
 *              GNU Lesser General Public Licence (LGPL) version 3,             *  
 *                  copied verbatim in the file "LICENSE"                       *
 ********************************************************************************/
#ifndef NEWDETECTORCONTFACT_H
#define NEWDETECTORCONTFACT_H

#include "FairContFact.h"

class FairContainer;

class CshineSsdContFact : public FairContFact
{
  private:
    void setAllContainers();
  public:
    CshineSsdContFact();
    ~CshineSsdContFact() {}
    FairParSet* createContainer(FairContainer*);
    ClassDef( CshineSsdContFact,0) // Factory for all CshineSsd parameter containers
};

#endif
