// 2026-12-18 5LHe -> 4He p pi- search on the Imp5 reduced trees (stage1), 0-60%, He4 yLab < -0.5.
// Q = M(4He + p pi-) - m(4He) - m(Lambda_PDG), with the measured p pi- mass (5LHe at Q = -B_Lambda = -3.1 MeV).
// k* uses the fixed Lambda mass, as the CF analysis. Samples: imp5 (all), moderate- and tight-emulated subsets
// (daughter DCA, L/dL, nHitsFit of both daughters). ME: Lambdas x He4 from a pool (cent9, 1-cm PV-z class, depth 10).
#include "TFile.h"
#include "TTree.h"
#include "TVector3.h"
#include "TLorentzVector.h"
#include "TString.h"
#include "TH1D.h"
#include "TH2D.h"
#include <vector>
#include <deque>
#include <map>
#include <fstream>
#include <cstdio>
#include <cmath>
#ifdef __MAKECINT__
#pragma link C++ class std::vector<TVector3>+;
#endif
namespace he5 {
const double mHe=3.72738, mLam=1.115683;
struct HeEntry { TLorentzVector p4; };
double Kstar(const TLorentzVector& a,const TLorentzVector& b){TLorentzVector d=a-b,s=a+b;d.Boost(-s.BoostVector());return .5*d.Vect().Mag();}
double LineDist(const TVector3& o,const TVector3& dir,const TVector3& x){TVector3 u=dir.Unit();TVector3 w=x-o;return (w-u*(w.Dot(u))).Mag();}
}
void he5scan(const char* list,const char* out){
  using namespace he5;
  const char* S[3]={"imp5","moderate","tight"};
  TFile fo(out,"RECREATE");
  TH2D *hKM[3][2],*hQM[3][2],*hQdV[3],*hQdPV[3]; TH1D* hN=new TH1D("hN","counters",10,0,10);
  for(int s=0;s<3;s++){ for(int m=0;m<2;m++){
      hKM[s][m]=new TH2D(Form("hKM_%s_%s",S[s],m?"ME":"SE"),";k* [GeV/c];m_{p#pi} [GeV/c^{2}]",100,0,0.5,200,1.05,1.25);
      hQM[s][m]=new TH2D(Form("hQM_%s_%s",S[s],m?"ME":"SE"),";Q [GeV];m_{p#pi} [GeV/c^{2}]",160,-0.02,0.06,200,1.05,1.25); }
    hQdV[s]=new TH2D(Form("hQdV_%s",S[s]),";Q [GeV];d(^{4}He line, #Lambda vertex) [cm]",160,-0.02,0.06,100,0,10);
    hQdPV[s]=new TH2D(Form("hQdPV_%s",S[s]),";Q [GeV];d(^{4}He line, PV) [cm]",160,-0.02,0.06,100,0,5); }
  std::map<long,std::deque<HeEntry> > pool;
  std::ifstream in(list); std::string fn; int nf=0;
  std::vector<TVector3> *he4P=0,*lamP=0,*gMom=0,*org=0; std::vector<int> *he4S=0,*ti=0,*lpS=0,*lnS=0; std::vector<float>* lf=0; std::vector<double>* ld=0;
  double pvx,pvy,pvz; int cent9;
  while(in>>fn){
    TFile* f=TFile::Open(fn.c_str()); if(!f||f->IsZombie()){printf("BADFILE %s\n",fn.c_str());continue;}
    TTree* t=(TTree*)f->Get("femtoLambdaReducedEvents"); t->SetBranchStatus("*",0);
    const char* on[]={"he4P","lambdaP","trackGlobalMomentum","trackOrigin","he4TrackSlot","trackInt","lambdaFloat","lambdaDouble",
                      "lambdaProtonTrackSlot","lambdaPionTrackSlot","pvX","pvY","pvZ","cent9"};
    for(unsigned k=0;k<sizeof(on)/sizeof(on[0]);k++) t->SetBranchStatus(Form("%s*",on[k]),1);
    t->SetBranchAddress("he4P",&he4P);t->SetBranchAddress("lambdaP",&lamP);t->SetBranchAddress("trackGlobalMomentum",&gMom);
    t->SetBranchAddress("trackOrigin",&org);t->SetBranchAddress("he4TrackSlot",&he4S);t->SetBranchAddress("trackInt",&ti);
    t->SetBranchAddress("lambdaFloat",&lf);t->SetBranchAddress("lambdaDouble",&ld);
    t->SetBranchAddress("lambdaProtonTrackSlot",&lpS);t->SetBranchAddress("lambdaPionTrackSlot",&lnS);
    t->SetBranchAddress("pvX",&pvx);t->SetBranchAddress("pvY",&pvy);t->SetBranchAddress("pvZ",&pvz);t->SetBranchAddress("cent9",&cent9);
    for(Long64_t i=0;i<t->GetEntries();i++){
      t->GetEntry(i); if(cent9<2||cent9>8) continue; hN->Fill(0);
      const TVector3 pv(pvx,pvy,pvz); const long cls=cent9*1000+long(std::floor(pvz));
      std::vector<int> heIdx; std::vector<TLorentzVector> he4;
      for(size_t h=0;h<he4P->size();h++){TLorentzVector p4;p4.SetVectM((*he4P)[h],mHe); if(p4.Rapidity()<-0.5){heIdx.push_back(h);he4.push_back(p4);}}
      const size_t nl=lamP->size();
      for(size_t l=0;l<nl;l++){
        const float* v=&(*lf)[l*22]; const double* d=&(*ld)[l*4]; const double m=v[3];
        const int ps=(*lpS)[l],ns=(*lnS)[l]; const int nhp=(*ti)[ps*10+3],nhn=(*ti)[ns*10+3];
        const double ldl=v[11];
        bool pass[3]={true, d[0]>=1.0&&d[1]>=2.0&&ldl>=7&&nhp>=20&&nhn>=20, d[0]>=1.0&&d[1]>=2.5&&ldl>=10&&nhp>=25&&nhn>=25};
        TLorentzVector lamFix,lamMeas; lamFix.SetVectM((*lamP)[l],mLam); lamMeas.SetVectM((*lamP)[l],m);
        const TVector3 vtx(v[0],v[1],v[2]);
        for(size_t h=0;h<he4.size();h++){
          const int hs=(*he4S)[heIdx[h]]; if(hs==ps||hs==ns){hN->Fill(1);continue;}
          const double ks=Kstar(lamFix,he4[h]); const double Q=(lamMeas+he4[h]).M()-mHe-mLam;
          const double dV=LineDist((*org)[hs],(*gMom)[hs],vtx), dPV=LineDist((*org)[hs],(*gMom)[hs],pv);
          for(int s=0;s<3;s++) if(pass[s]){ hKM[s][0]->Fill(ks,m); if(ks<0.3){hQM[s][0]->Fill(Q,m); if(m>1.107&&m<1.125){hQdV[s]->Fill(Q,dV);hQdPV[s]->Fill(Q,dPV);}} }
        }
        std::deque<HeEntry>& P=pool[cls];
        for(size_t h=0;h<P.size();h++){
          const double ks=Kstar(lamFix,P[h].p4); const double Q=(lamMeas+P[h].p4).M()-mHe-mLam;
          for(int s=0;s<3;s++) if(pass[s]){ hKM[s][1]->Fill(ks,m); if(ks<0.3)hQM[s][1]->Fill(Q,m); }
        }
      }
      if(!he4.empty()){ std::deque<HeEntry>& P=pool[cls]; for(size_t h=0;h<he4.size();h++){HeEntry e;e.p4=he4[h];P.push_back(e);} while(P.size()>10)P.pop_front(); hN->Fill(2,he4.size()); }
      if(nl) hN->Fill(3,nl);
    }
    delete f; nf++;
  }
  printf("HE5SCAN_DONE files=%d\n",nf); fo.Write(); fo.Close();
}
