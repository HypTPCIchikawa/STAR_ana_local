#include "TFile.h"
#include "TH2D.h"
#include "TH1D.h"
#include <cstdio>
// Dump the SE and ME (Q, m_ppi) maps of each sample (k* < 0.3) as text: Q m SE ME
void dumpq(const char* in,const char* outdir){
  TFile* f=TFile::Open(in); const char* S[3]={"imp5","moderate","tight"};
  for(int s=0;s<3;s++){ TH2D* a=(TH2D*)f->Get(Form("hQM_%s_SE",S[s])); TH2D* b=(TH2D*)f->Get(Form("hQM_%s_ME",S[s]));
    FILE* o=fopen(Form("%s/qm_%s.txt",outdir,S[s]),"w");
    for(int i=1;i<=a->GetNbinsX();i++) for(int j=1;j<=a->GetNbinsY();j++) fprintf(o,"%.5f %.5f %g %g\n",a->GetXaxis()->GetBinCenter(i),a->GetYaxis()->GetBinCenter(j),a->GetBinContent(i,j),b->GetBinContent(i,j));
    fclose(o);
    TH2D* c=(TH2D*)f->Get(Form("hKM_%s_SE",S[s])); TH2D* d=(TH2D*)f->Get(Form("hKM_%s_ME",S[s]));
    o=fopen(Form("%s/km_%s.txt",outdir,S[s]),"w");
    for(int i=1;i<=c->GetNbinsX();i++) for(int j=1;j<=c->GetNbinsY();j++) fprintf(o,"%.4f %.5f %g %g\n",c->GetXaxis()->GetBinCenter(i),c->GetYaxis()->GetBinCenter(j),c->GetBinContent(i,j),d->GetBinContent(i,j));
    fclose(o);
    TH2D* e=(TH2D*)f->Get(Form("hQdV_%s",S[s])); o=fopen(Form("%s/qdv_%s.txt",outdir,S[s]),"w");
    for(int i=1;i<=e->GetNbinsX();i++) for(int j=1;j<=e->GetNbinsY();j++) if(e->GetBinContent(i,j)) fprintf(o,"%.5f %.3f %g\n",e->GetXaxis()->GetBinCenter(i),e->GetYaxis()->GetBinCenter(j),e->GetBinContent(i,j));
    fclose(o); }
  TH1D* n=(TH1D*)f->Get("hN"); printf("events %g sharedTrackPairs %g he4 %g lambdas %g\n",n->GetBinContent(1),n->GetBinContent(2),n->GetBinContent(3),n->GetBinContent(4));
}
