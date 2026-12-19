// Dump per-period kstar spectra split by He4 yLab bin (incl. under and overflow), SE and ME, signal and sidebands,
// centrality groups c00_60 (2-8), c00_20 (6-8), c20_60 (2-5). Closure: yLab below -0.5 sum vs the YLabBelow 2D histograms.
#include <fstream>
#include <string>
#include <cmath>
#include <algorithm>
#include "TFile.h"
#include "TH2.h"
#include "TH3.h"
#include "TString.h"
void DumpYThr(const char* list, const char* out){
  std::ifstream in(list); std::string f; std::ofstream o(out); int ip=0; double maxd=0;
  const char* reg[3]={"signal","leftSB","rightSB"}; const char* se[2]={"SE","ME"};
  int glo[3]={2,6,2}, ghi[3]={8,8,5}; const char* gn[3]={"c00_60","c00_20","c20_60"};
  while(std::getline(in,f)){ if(f.empty())continue; TFile* F=TFile::Open(f.c_str());
    for(int s=0;s<2;s++)for(int r=0;r<3;r++){
      TH3* h=(TH3*)F->Get(Form("hKstar%sVsHe4YLabVsCent_lambda_he4_%s",se[s],reg[r]));
      TH2* b=(TH2*)F->Get(Form("hKstar%sVsCent_lambda_he4_%s_YLabBelow",se[s],reg[r]));
      for(int g=0;g<3;g++){ int zl=h->GetZaxis()->FindBin(glo[g]), zh=h->GetZaxis()->FindBin(ghi[g]);
        for(int iy=0;iy<=9;iy++){ o<<ip<<" "<<se[s]<<" "<<reg[r]<<" "<<gn[g]<<" "<<iy;
          for(int ix=1;ix<=200;ix++){ double v=0; for(int iz=zl;iz<=zh;iz++) v+=h->GetBinContent(ix,iy,iz); o<<" "<<v;} o<<"\n";}
        for(int ix=1;ix<=200;ix++){ double a=0,c=0; for(int iz=zl;iz<=zh;iz++){ for(int iy=0;iy<=4;iy++) a+=h->GetBinContent(ix,iy,iz);
            c+=b->GetBinContent(ix,b->GetYaxis()->FindBin(iz-1));} maxd=std::max(maxd,fabs(a-c));}
      }}
    F->Close(); ip++; }
  printf("periods %d maxClosureDiff %g\n",ip,maxd); if(ip==23&&maxd<0.5) printf("YTHR_DUMP_PASS\n");
}
