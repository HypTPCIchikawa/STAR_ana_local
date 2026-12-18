// 2026-12-18 cutopt: from the he5cut pair tree (Imp5 Lambda x He4, k* < 0.3, 0-60%) compare, per Lambda cut,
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
void cutopt(const char* in,const char* outtxt){
  TFile* f=TFile::Open(in); TTree* t=(TTree*)f->Get("pairs");
  Char_t se; Short_t nhp,nhn; Float_t ks,Q,m,dcap,dcapi,ldl,L,chi2,topo,dd,dpvL,cosp,pHe,pL,vlls;
  t->SetBranchAddress("se",&se);t->SetBranchAddress("nhp",&nhp);t->SetBranchAddress("nhn",&nhn);t->SetBranchAddress("ks",&ks);
  t->SetBranchAddress("Q",&Q);t->SetBranchAddress("m",&m);t->SetBranchAddress("dcap",&dcap);t->SetBranchAddress("dcapi",&dcapi);
  t->SetBranchAddress("ldl",&ldl);t->SetBranchAddress("L",&L);t->SetBranchAddress("chi2",&chi2);t->SetBranchAddress("topo",&topo);
  t->SetBranchAddress("dd",&dd);t->SetBranchAddress("dpvL",&dpvL);t->SetBranchAddress("cosp",&cosp);t->SetBranchAddress("pHe",&pHe);
  t->SetBranchAddress("pL",&pL);t->SetBranchAddress("vlls",&vlls);
  // Part A: variables and bin edges
  const int NV=12; const char* vn[NV]={"dcap","dcapi","ldl","L","nhmin","chi2","topo","dd","dpvL","cosp","pHe","pL"};
  std::vector<std::vector<double> > ed(NV);
  double e0[]={0.7,0.85,1.0,1.3,1.7,2.5,5,100}; double e1[]={1.0,1.5,2.0,2.5,3.0,4.0,6.0,100}; double e2[]={-100,3,5,7,10,15,25,1000};
  double e3[]={0,2,4,6,8,12,20,1000}; double e4[]={0,20,25,30,35,40,100}; double e5[]={0,0.5,1,2,3,5,1000}; double e6[]={0,0.5,1,2,3,5,1000};
  double e7[]={0,0.2,0.4,0.6,0.8,1.0,1.5,100}; double e8[]={0,0.1,0.2,0.3,0.5,1,100}; double e9[]={0.9,0.998,0.999,0.9995,0.9998,0.9999,1.01};
  double e10[]={0,1,1.5,2,2.5,3,4,100}; double e11[]={0,0.3,0.5,0.7,0.9,1.2,100};
  double* ee[NV]={e0,e1,e2,e3,e4,e5,e6,e7,e8,e9,e10,e11}; int ne[NV]={8,8,8,8,7,7,7,8,7,7,8,7};
  for(int v=0;v<NV;v++) ed[v].assign(ee[v],ee[v]+ne[v]);
  std::vector<std::vector<Acc> > A(NV); for(int v=0;v<NV;v++) A[v].resize(ne[v]-1);
  // Part B: grid
  const double gp[]={0.7,0.85,1.0}, gpi[]={1.0,1.5,2.0,2.5}, gl[]={-1e9,3,5,7,10}; const int gn[]={15,20,25};
  const int NB=3*4*5*3; std::vector<Acc> B(NB);
  // extra single cuts on top of Imp5 and of moderate
  const int NX=10; const char* xn[NX]={"imp5","imp5+cosp>0.9995","imp5+dpvL<0.3","imp5+dd<0.6","imp5+topo<2","imp5+chi2<2","imp5+L>4","imp5+pL>0.5","moderate","tight"};
  std::vector<Acc> X(NX), Xv(NX); // Xv: with the pair veto Q < 0 (for k* bookkeeping)
  const Long64_t n=t->GetEntries(); printf("entries %lld\n",n);
  for(Long64_t i=0;i<n;i++){
    t->GetEntry(i); const int nh=std::min(nhp,nhn);
    const double val[NV]={dcap,dcapi,ldl,L,(double)nh,chi2,topo,dd,dpvL,cosp,pHe,pL};
    for(int v=0;v<NV;v++){ const std::vector<double>& e=ed[v]; for(size_t b=0;b+1<e.size();b++) if(val[v]>=e[b]&&val[v]<e[b+1]){A[v][b].add(se,ks,Q,m);break;} }
    int k=0;
    for(int a=0;a<3;a++) for(int b=0;b<4;b++) for(int c=0;c<5;c++) for(int d=0;d<3;d++,k++)
      if(dcap>=gp[a]&&dcapi>=gpi[b]&&ldl>=gl[c]&&nh>=gn[d]) B[k].add(se,ks,Q,m);
    const bool mod=dcap>=1.0&&dcapi>=2.0&&ldl>=7&&nh>=20, tig=dcap>=1.0&&dcapi>=2.5&&ldl>=10&&nh>=25;
    const bool px[NX]={true,cosp>0.9995,dpvL<0.3,dd<0.6,topo<2,chi2<2,L>4,pL>0.5,mod,tig};
    for(int x=0;x<NX;x++) if(px[x]){ X[x].add(se,ks,Q,m); if(Q>=0) Xv[x].add(se,ks,Q,m); }
    if(i%20000000==0) printf("  %lld\n",i);
  }
  FILE* o=fopen(outtxt,"w");
  auto pr=[&](const char* tag,const Acc& a){ fprintf(o,"%s ex %.1f err %.1f se5 %.0f me5 %.0f K %.4f S1 %.1f N1 %.0f S2 %.1f N2 %.0f\n",tag,a.ex(),std::sqrt(a.se5+a.me5*std::pow(a.meC>0?a.seC/a.meC:0,2)),a.se5,a.me5,a.meC>0?a.seC/a.meC:0,a.S(1),a.N(1),a.S(2),a.N(2)); };
  for(int v=0;v<NV;v++) for(size_t b=0;b<A[v].size();b++) pr(Form("A %s %g %g",vn[v],ed[v][b],ed[v][b+1]),A[v][b]);
  int k=0;
  for(int a=0;a<3;a++) for(int b=0;b<4;b++) for(int c=0;c<5;c++) for(int d=0;d<3;d++,k++) pr(Form("B dcap>=%g dcapi>=%g ldl>=%g nh>=%d",gp[a],gpi[b],gl[c]<-1e8?0:gl[c],gn[d]),B[k]);
  for(int x=0;x<NX;x++){ pr(Form("X %s",xn[x]),X[x]); pr(Form("V %s(Q>=0)",xn[x]),Xv[x]); }
  fclose(o); printf("CUTOPT_DONE\n");
}
