#include "TFile.h"
#include "TH2D.h"
#include "TH1D.h"
#include "TF1.h"
#include "TFitResult.h"
#include <cstdio>
#include "TSystem.h"
// 2026-12-18: Lambda peak template (double Gaussian, common mean) + threshold background
// (x-mth)^a * (b0 + b1 (x-m0) + b2 (x-m0)^2), mth = m_p + m_pi, fitted to the 0-60% ME mass, all k* < 1 GeV/c.
// Also prints the old pol2 fit for comparison. The fitted a, s1, s2, ratio are then fixed in the SE/ME purity fits.
void thrshape(const char* f,const char* cut){
  TFile* F=TFile::Open(f); TH2D* s=0;
  for(int c=2;c<=8;++c){TH2D* h=(TH2D*)F->Get(Form("mix/hKstarMass_Mixed_4He_CentBin%d",c)); if(!s){s=(TH2D*)h->Clone("s");s->SetDirectory(0);} else s->Add(h);}
  TH1D* m=s->ProjectionY("m",1,s->GetXaxis()->FindBin(0.999),"e");
  const double mth=0.938272+0.139570, m0=1.11596;
  TF1 p("p",Form("[0]*(exp(-0.5*((x-[1])/[2])^2)+[6]*exp(-0.5*((x-[1])/[7])^2))+[3]+[4]*(x-%.5f)+[5]*(x-%.5f)^2",m0,m0),1.08,1.15);
  p.SetParameters(m->GetMaximum(),1.1158,0.00105,0,0,0); p.SetParameter(6,0.25); p.SetParameter(7,0.002);
  p.SetParLimits(2,0.0005,0.003); p.SetParLimits(6,0,5); p.SetParLimits(7,0.0015,0.012);
  m->Fit(&p,"QNR0","",1.08,1.15); TFitResultPtr rp=m->Fit(&p,"SQNR0","",1.08,1.15);
  // T(x) = 1-exp(-((x-mth)/c)^a): ~((x-mth)/c)^a just above threshold, saturates to 1 for x-mth >> c
  TF1 t("thrfit",Form("[0]*(exp(-0.5*((x-[1])/[2])^2)+[6]*exp(-0.5*((x-[1])/[7])^2))+(1-exp(-pow((x-%.6f)/[9],[8])))*([3]+[4]*(x-%.5f)+[5]*(x-%.5f)^2)",mth,m0,m0),1.08,1.15);
  for(int i=0;i<8;i++) t.SetParameter(i,p.GetParameter(i));
  t.SetParameter(8,1.0); t.SetParLimits(8,0.2,6.0); t.SetParameter(9,0.015); t.SetParLimits(9,0.001,2.0);
  t.SetParLimits(2,0.0005,0.003); t.SetParLimits(6,0,5); t.SetParLimits(7,0.0015,0.012);
  // start the background amplitude so that it matches the pol2 one at m0
  t.SetParameter(3,p.GetParameter(3)); t.SetParameter(4,p.GetParameter(4)); t.SetParameter(5,p.GetParameter(5));
  m->Fit(&t,"QNR0","",1.08,1.15); TFitResultPtr rt=m->Fit(&t,"SQNR0","",1.08,1.15);
  printf("THRSHAPE %s pol2: status=%d chi2/ndf=%.1f/%d | thr: status=%d cov=%d chi2/ndf=%.1f/%d mean=%.6f s1=%.6f s2=%.6f ratio=%.5f a=%.4f+-%.4f c=%.5f+-%.5f\n",cut,
    int(rp),p.GetChisquare(),p.GetNDF(),int(rt),rt->CovMatrixStatus(),t.GetChisquare(),t.GetNDF(),t.GetParameter(1),t.GetParameter(2),t.GetParameter(7),t.GetParameter(6),t.GetParameter(8),t.GetParError(8),t.GetParameter(9),t.GetParError(9));
  // residual table for the report: x, data, pol2 total, thr total, pull pol2, pull thr
  FILE* o=fopen(Form("%s/thrresid_%s.dat",gSystem->Getenv("THR_OUT"),cut),"w");
  for(int b=m->FindBin(1.0801);b<=m->FindBin(1.1499);b++){double x=m->GetBinCenter(b),y=m->GetBinContent(b),e=m->GetBinError(b);
    fprintf(o,"%.5f %g %g %g %g %g\n",x,y,p.Eval(x),t.Eval(x),e>0?(y-p.Eval(x))/e:0,e>0?(y-t.Eval(x))/e:0);} fclose(o);
}
