#include "TFile.h"
#include "TH2D.h"
#include "TH1D.h"
#include "TF1.h"
#include <cstdio>
void resid(const char* f,const char* out){
  TFile* F=TFile::Open(f); TH2D* s=0;
  for(int c=2;c<=8;++c){TH2D* h=(TH2D*)F->Get(Form("mix/hKstarMass_Mixed_4He_CentBin%d",c)); if(!s){s=(TH2D*)h->Clone("s");s->SetDirectory(0);} else s->Add(h);}
  TH1D* m=s->ProjectionY("m",1,s->GetXaxis()->FindBin(0.999),"e");
  TF1 f1("f1","gaus(0)+pol2(3)",1.08,1.15); f1.SetParameters(m->GetMaximum(),1.1158,0.0013,0,0,0); m->Fit(&f1,"SQNR0","",1.08,1.15);
  TF1 f2("f2","[0]*(exp(-0.5*((x-[1])/[2])^2)+[6]*exp(-0.5*((x-[1])/[7])^2))+pol2(3)",1.08,1.15);
  f2.SetParameters(m->GetMaximum(),1.1158,0.0012,0,0,0); f2.SetParameter(6,0.2); f2.SetParameter(7,0.003);
  f2.SetParLimits(2,0.0005,0.003); f2.SetParLimits(6,0,5); f2.SetParLimits(7,0.0015,0.012); m->Fit(&f2,"SQNR0","",1.08,1.15);
  TF1 b2("b2","pol2",1.08,1.15); for(int i=0;i<3;++i) b2.SetParameter(i,f2.GetParameter(3+i));
  FILE* o=fopen(out,"w");
  for(int i=1;i<=m->GetNbinsX();++i){double x=m->GetBinCenter(i); if(x<1.075||x>1.16) continue;
    double y=m->GetBinContent(i),e=m->GetBinError(i); fprintf(o,"%g %g %g %g %g %g\n",x,y,f1.Eval(x),f2.Eval(x),(y-f1.Eval(x))/e,(y-f2.Eval(x))/e);} fclose(o);
}
