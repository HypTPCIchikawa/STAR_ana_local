#include "TFile.h"
#include "TH2D.h"
#include <cstdio>
// Dump the 0-60% (cent9 2-8) SE and ME (k*, m_ppi) histograms as text: kstar_center mass_center SE ME
void dump2d(const char* f,const char* out){
  TFile* F=TFile::Open(f); TH2D *s=0,*m=0;
  for(int c=2;c<=8;++c){
    TH2* a=(TH2*)F->Get(Form("true/hKstarMass_4He_CentBin%d",c)); TH2* b=(TH2*)F->Get(Form("mix/hKstarMass_Mixed_4He_CentBin%d",c));
    if(!s){s=(TH2D*)a->Clone("s");s->SetDirectory(0);m=(TH2D*)b->Clone("m");m->SetDirectory(0);} else {s->Add(a);m->Add(b);} }
  FILE* o=fopen(out,"w"); fprintf(o,"# kstar mass SE ME  (kbins %d [%g,%g], mbins %d [%g,%g])\n",s->GetNbinsX(),s->GetXaxis()->GetXmin(),s->GetXaxis()->GetXmax(),s->GetNbinsY(),s->GetYaxis()->GetXmin(),s->GetYaxis()->GetXmax());
  for(int i=1;i<=s->GetNbinsX();i++){ if(s->GetXaxis()->GetBinCenter(i)>0.6) break;
    for(int j=1;j<=s->GetNbinsY();j++) fprintf(o,"%.4f %.5f %g %g\n",s->GetXaxis()->GetBinCenter(i),s->GetYaxis()->GetBinCenter(j),s->GetBinContent(i,j),m->GetBinContent(i,j)); }
  fclose(o);
}
