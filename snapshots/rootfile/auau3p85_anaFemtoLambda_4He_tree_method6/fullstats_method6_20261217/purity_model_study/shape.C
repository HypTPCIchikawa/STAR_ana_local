#include "TFile.h"
#include "TH2D.h"
#include "TH1D.h"
#include "TF1.h"
#include "TFitResult.h"
#include <cstdio>
// Lambda peak template: double Gaussian (common mean) + pol2 on the 0-60% ME pair mass, all k* < 1 GeV/c.
void shape(const char* f){
  TFile* F=TFile::Open(f); TH2D* s=0;
  for(int c=2;c<=8;++c){TH2D* h=(TH2D*)F->Get(Form("mix/hKstarMass_Mixed_4He_CentBin%d",c)); if(!s){s=(TH2D*)h->Clone("s");s->SetDirectory(0);} else s->Add(h);}
  TH1D* m=s->ProjectionY("m",1,s->GetXaxis()->FindBin(0.999),"e");
  TF1 f2("f2","[0]*(exp(-0.5*((x-[1])/[2])^2)+[6]*exp(-0.5*((x-[1])/[7])^2))+pol2(3)",1.08,1.15);
  f2.SetParameters(m->GetMaximum(),1.1158,0.0012,0,0,0); f2.SetParameter(6,0.2); f2.SetParameter(7,0.003);
  f2.SetParLimits(2,0.0005,0.003); f2.SetParLimits(6,0,5); f2.SetParLimits(7,0.0015,0.012);
  TFitResultPtr r=m->Fit(&f2,"SQNR0","",1.08,1.15);
  printf("SHAPE status=%d chi2/ndf=%.1f/%d mean=%.6f s1=%.6f s2=%.6f ratio=%.5f\n",int(r),f2.GetChisquare(),f2.GetNDF(),f2.GetParameter(1),f2.GetParameter(2),f2.GetParameter(7),f2.GetParameter(6));
  TF1 f1("f1","gaus(0)+pol2(3)",1.08,1.15); f1.SetParameters(m->GetMaximum(),1.1158,0.0013,0,0,0);
  m->Fit(&f1,"SQNR0","",1.08,1.15); printf("SINGLE chi2/ndf=%.1f/%d\n",f1.GetChisquare(),f1.GetNDF());
}
