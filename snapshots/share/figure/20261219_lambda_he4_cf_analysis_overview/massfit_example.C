// Illustration only: Lambda mass in Lambda-He4 SE (or ME) pairs, He4 yLab < -0.5, 0-60% (cent9 2-8), for a kstar range,
// fitted like Tfx_h1 (Poisson likelihood; double Gauss with ME-fixed shape; threshold x pol2 background, threshold fixed).
#include <fstream>
#include "TFile.h"
#include "TH2.h"
#include "TF1.h"
#include "TString.h"
void massfit_example(const char* in, const char* dir, double kmax, double mth, double c, double a,
                     double s1, double s2, double ratio, const char* out){
  TFile F(in); TH1D* m=0;
  for(int cb=2;cb<=8;cb++){ TH2* h=(TH2*)F.Get(Form("%s/hKstarMass%s_4He_CentBin%d",dir,TString(dir)=="mix"?"_Mixed":"",cb));
    TH1D* p=h->ProjectionY(Form("p%d",cb),1,h->GetXaxis()->FindBin(kmax-1e-6)); if(!m){m=(TH1D*)p->Clone("m");m->SetDirectory(0);} else m->Add(p);}
  const double m0=1.11596;
  TString bg=Form("(1-exp(-pow((x-%.8f)/%.8f,%.6f)))*([3]+[4]*(x-%.8f)+[5]*(x-%.8f)^2)",mth,c,a,m0,m0);
  TF1 f("f",("[0]*(exp(-0.5*((x-[1])/[2])^2)+[6]*exp(-0.5*((x-[1])/[7])^2))+"+bg).Data(),1.08,1.15);
  double pk=m->GetBinContent(m->FindBin(m0));
  f.SetParameters(pk,m0,s1,m->GetBinContent(m->FindBin(1.14)),0,0,ratio,s2); f.FixParameter(2,s1); f.FixParameter(6,ratio); f.FixParameter(7,s2);
  f.SetParLimits(1,1.11,1.12); m->Fit(&f,"SQNRL0");
  TF1 b("b",bg.Data(),1.08,1.15); for(int i=3;i<6;i++) b.SetParameter(i,f.GetParameter(i));
  std::ofstream o(out); double tot=0,bgs=0;
  for(int i=1;i<=m->GetNbinsX();i++){ double x=m->GetBinCenter(i); o<<"P "<<x<<" "<<m->GetBinContent(i)<<" "<<m->GetBinError(i)<<"\n";
    if(x>1.10708&&x<1.12484){tot+=m->GetBinContent(i); bgs+=b.Eval(x);} }
  for(int i=0;i<=700;i++){ double x=1.08+i*0.0001; o<<"C "<<x<<" "<<f.Eval(x)<<" "<<(x>mth?b.Eval(x):0)<<"\n";}
  printf("RESULT %s kmax %.2f total %.0f bg %.1f purity %.4f\n",dir,kmax,tot,bgs,1-bgs/tot);
}
