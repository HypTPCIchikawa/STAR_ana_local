#include "TFile.h"
#include "TH2D.h"
#include <cstdio>
// SE/ME pair counts per centrality bin (2..8) in k* ranges, signal window and sidebands.
void centcomp(const char* f){
  TFile* F=TFile::Open(f);
  double ks[4][2]={{0,0.1},{0.1,0.3},{0.4,0.5},{0,1.0}};
  double ms[3][2]={{1.107,1.125},{1.080,1.100},{1.132,1.150}};
  const char* mn[3]={"win","lowSB","highSB"};
  for(int c=2;c<=8;++c) for(int i=0;i<2;++i){
    TH2D* h=(TH2D*)F->Get(Form("%s/hKstarMass_%s4He_CentBin%d",i?"mix":"true",i?"Mixed_":"",c));
    for(int k=0;k<4;++k) for(int m=0;m<3;++m){
      int k1=h->GetXaxis()->FindBin(ks[k][0]+1e-6),k2=h->GetXaxis()->FindBin(ks[k][1]-1e-6);
      int m1=h->GetYaxis()->FindBin(ms[m][0]+1e-6),m2=h->GetYaxis()->FindBin(ms[m][1]-1e-6);
      printf("CC %d %s %.1f-%.1f %s %.10g\n",c,i?"ME":"SE",ks[k][0],ks[k][1],mn[m],h->Integral(k1,k2,m1,m2));
    }
  }
}
