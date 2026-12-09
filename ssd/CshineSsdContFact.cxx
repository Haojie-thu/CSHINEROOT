/********************************************************************************
 *    Copyright (C) 2014 GSI Helmholtzzentrum fuer Schwerionenforschung GmbH    *
 *                                                                              *
 *              This software is distributed under the terms of the             * 
 *              GNU Lesser General Public Licence (LGPL) version 3,             *  
 *                  copied verbatim in the file "LICENSE"                       *
 ********************************************************************************/
#include "CshineSsdContFact.h"

#include "CshineSsdGeoPar.h"

#include "FairRuntimeDb.h"

#include <iostream>

ClassImp(CshineSsdContFact)

static CshineSsdContFact gCshineSsdContFact;

CshineSsdContFact::CshineSsdContFact()
  : FairContFact()
{
  /** Constructor (called when the library is loaded) */
  fName="CshineSsdContFact";
  fTitle="Factory for parameter containers in libCshineSsd";
  setAllContainers();
  FairRuntimeDb::instance()->addContFactory(this);
}

void CshineSsdContFact::setAllContainers()
{
  /** Creates the Container objects with all accepted
      contexts and adds them to
      the list of containers for the CshineSsd library.
  */

  FairContainer* p= new FairContainer("CshineSsdGeoPar",
                                      "CshineSsd Geometry Parameters",
                                      "TestDefaultContext");
  p->addContext("TestNonDefaultContext");

  containers->Add(p);
}

FairParSet* CshineSsdContFact::createContainer(FairContainer* c)
{
  /** Calls the constructor of the corresponding parameter container.
      For an actual context, which is not an empty string and not
      the default context
      of this container, the name is concatinated with the context.
  */
  const char* name=c->GetName();
  FairParSet* p=NULL;
  if (strcmp(name,"CshineSsdGeoPar")==0) {
    p=new CshineSsdGeoPar(c->getConcatName().Data(),
                            c->GetTitle(),c->getContext());
  }
  return p;
}
