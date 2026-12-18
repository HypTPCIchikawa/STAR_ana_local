#include "TFile.h"
#include "TTree.h"
#include "TVector3.h"
#include "TString.h"
#include <vector>
#include <cstdio>
#ifdef __MAKECINT__
#pragma link C++ class std::vector<TVector3>+;
#endif
void probe(const char* fn){
  TFile* f=TFile::Open(fn); TTree* t=(TTree*)f->Get("femtoLambdaReducedEvents");
  std::vector<TVector3> *he4P=0,*lamP=0,*gMom=0,*pMom=0,*org=0; std::vector<int> *he4S=0,*ti=0; std::vector<float>* lf=0; double pvx,pvy,pvz; int cent9;
  t->SetBranchStatus("*",0);
  const char* on[]={"he4P","lambdaP","trackGlobalMomentum","trackPrimaryMomentum","trackOrigin","he4TrackSlot","trackInt","lambdaFloat","pvX","pvY","pvZ","cent9"};
  for(unsigned k=0;k<sizeof(on)/sizeof(on[0]);k++) t->SetBranchStatus(Form("%s*",on[k]),1);
  t->SetBranchAddress("he4P",&he4P);t->SetBranchAddress("lambdaP",&lamP);t->SetBranchAddress("trackGlobalMomentum",&gMom);t->SetBranchAddress("trackPrimaryMomentum",&pMom);
  t->SetBranchAddress("trackOrigin",&org);t->SetBranchAddress("he4TrackSlot",&he4S);t->SetBranchAddress("trackInt",&ti);t->SetBranchAddress("lambdaFloat",&lf);
  t->SetBranchAddress("pvX",&pvx);t->SetBranchAddress("pvY",&pvy);t->SetBranchAddress("pvZ",&pvz);t->SetBranchAddress("cent9",&cent9);
  int shown=0; long nhe=0,nlam=0,nboth=0;
  for(Long64_t i=0;i<t->GetEntries();i++){ t->GetEntry(i); nhe+=he4P->size(); nlam+=lamP->size(); if(he4P->size()&&lamP->size()) nboth++;
    if(shown<6 && he4P->size()){ int s=(*he4S)[0]; TVector3 h=(*he4P)[0],g=(*gMom)[s],p=(*pMom)[s],o=(*org)[s];
      printf("he4P %.3f %.3f %.3f | pMom %.3f %.3f %.3f | gMom %.3f %.3f %.3f | origin %.2f %.2f %.2f | PV %.2f %.2f %.2f | charge %d nfit %d | nlam %zu\n",h.X(),h.Y(),h.Z(),p.X(),p.Y(),p.Z(),g.X(),g.Y(),g.Z(),o.X(),o.Y(),o.Z(),pvx,pvy,pvz,(*ti)[s*10+2],(*ti)[s*10+3],lamP->size());
      if(lamP->size()) printf("   lambda x %.2f %.2f %.2f mass %.4f\n",(*lf)[0],(*lf)[1],(*lf)[2],(*lf)[3]); shown++; } }
  printf("events %lld he4 %ld lambdas %ld events-with-both %ld\n",t->GetEntries(),nhe,nlam,nboth);
}
