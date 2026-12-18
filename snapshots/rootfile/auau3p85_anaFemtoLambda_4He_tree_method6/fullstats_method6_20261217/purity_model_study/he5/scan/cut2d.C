// 2026-12-18 cut2d: (DCA_p x L/dL x nHits>=20) cells of the cutopt quantities. Based on cutopt.C.
// cutopt: from the he5cut pair tree (Imp5 Lambda x He4, k* < 0.3, 0-60%) compare, per Lambda cut,
//  (a) the 5LHe-like excess: SE - K*ME in R5 = {T = Q-(m-mL) in [0,6] MeV, Q in [-8,-0.5] MeV, m 1.095-1.1126},
//      K = SE/ME in the control C = {same m, T in [15,45] MeV};
//  (b) the signal-Lambda pairs at k* < 0.10 and < 0.20 (window 1.107-1.125 minus linear sidebands 1.090-1.100,
//      1.132-1.142), the window count N, and the FOM S/sqrt(N) (CF statistical precision ~ sqrt(N)/S).
// Part A: one variable at a time on top of Imp5 (distribution of the excess and of the signal in bins of the variable).
// Part B: a grid of (DCA_p, DCA_pi, L/dL, nHitsFit) plus extra cuts.
#include "TFile.h"
#include "TTree.h"
#include <cstdio>
#include <cmath>
#include <vector>
#include <string>
const double mL=1.115683;
struct Acc { double se5=0,me5=0,seC=0,meC=0, w1=0,s1lo=0,s1hi=0, w2=0,s2lo=0,s2hi=0, hi1=0,hi1sb=0;
  void add(int se,double ks,double Q,double m){
    const double T=Q-(m-mL);
    if(m>1.095&&m<1.1126){ if(T>=0&&T<0.006&&Q>=-0.008&&Q<-0.0005){ if(se) se5++; else me5++; }
                           if(T>=0.015&&T<0.045){ if(se) seC++; else meC++; } }
    if(!se) return;
    const int w=(m>1.107&&m<1.125)?1:((m>1.090&&m<1.100)?2:((m>1.132&&m<1.142)?3:0));
    if(ks<0.2){ if(w==1)w2++; else if(w==2)s2lo++; else if(w==3)s2hi++; }
    if(ks<0.1){ if(w==1)w1++; else if(w==2)s1lo++; else if(w==3)s1hi++; }
  }
  double ex() const { return meC>0? se5-me5*seC/meC : 0; }
  double S(int k) const { return k==1? w1-(s1lo+s1hi)*18./20. : w2-(s2lo+s2hi)*18./20.; }
  double N(int k) const { return k==1? w1 : w2; }
};
void cut2d(const char* in,const char* outtxt){
  TFile* f=TFile::Open(in); TTree* t=(TTree*)f->Get("pairs");
  Char_t se; Short_t nhp,nhn; Float_t ks,Q,m,dcap,dcapi,ldl;
  t->SetBranchStatus("*",0); const char* br[]={"se","nhp","nhn","ks","Q","m","dcap","dcapi","ldl"}; for(int i=0;i<9;i++) t->SetBranchStatus(br[i],1);
  t->SetBranchAddress("se",&se);t->SetBranchAddress("nhp",&nhp);t->SetBranchAddress("nhn",&nhn);t->SetBranchAddress("ks",&ks);
  t->SetBranchAddress("Q",&Q);t->SetBranchAddress("m",&m);t->SetBranchAddress("dcap",&dcap);t->SetBranchAddress("dcapi",&dcapi);t->SetBranchAddress("ldl",&ldl);
  const double ep[]={0.7,0.85,1.0,1.3,1.7,100}; const double el[]={0,5,7,10,15,1e9}; const int np=5,nl=5;
  std::vector<Acc> A(np*nl*2);
  const Long64_t n=t->GetEntries();
  for(Long64_t i=0;i<n;i++){ t->GetEntry(i);
    int a=-1,b=-1; for(int k=0;k<np;k++) if(dcap>=ep[k]&&dcap<ep[k+1]) a=k; for(int k=0;k<nl;k++) if(ldl>=el[k]&&ldl<el[k+1]) b=k;
    if(a<0||b<0) continue; const int h=(std::min(nhp,nhn)>=20)?1:0; A[(a*nl+b)*2+h].add(se,ks,Q,m); }
  FILE* o=fopen(outtxt,"w");
  for(int a=0;a<np;a++) for(int b=0;b<nl;b++) for(int h=0;h<2;h++){ const Acc& x=A[(a*nl+b)*2+h];
    fprintf(o,"%g %g %g %g %d ex %.2f se5 %.0f me5 %.0f K %.6f S1 %.2f N1 %.0f S2 %.2f N2 %.0f\n",ep[a],ep[a+1],el[b],el[b+1],h,x.ex(),x.se5,x.me5,x.meC>0?x.seC/x.meC:0,x.S(1),x.N(1),x.S(2),x.N(2)); }
  fclose(o); printf("CUT2D_DONE\n");
}
