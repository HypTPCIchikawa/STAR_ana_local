// 2026-12-18 he5cut: flat tree of Imp5 Lambda x He4 pairs (k* < 0.3) with all Lambda cut variables, for a cut optimisation
// against 5LHe -> 4He p pi-. Based on he5scan.C.
// (orig header) 5LHe -> 4He p pi- search on the Imp5 reduced trees (stage1), 0-60%, He4 yLab < -0.5.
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
void he5cut(const char* list,const char* out){
  using namespace he5;
  TFile fo(out,"RECREATE"); TTree* tp=new TTree("pairs","Imp5 Lambda x He4, k*<0.3");
  Char_t se; Short_t cent,nhp,nhn; Float_t ks,Q,m,dcap,dcapi,ldl,L,chi2,topo,dd,dpvL,cosp,dV,dPV,pHe,pL,vlls;
  tp->Branch("se",&se,"se/B");tp->Branch("cent",&cent,"cent/S");tp->Branch("nhp",&nhp,"nhp/S");tp->Branch("nhn",&nhn,"nhn/S");
  tp->Branch("ks",&ks,"ks/F");tp->Branch("Q",&Q,"Q/F");tp->Branch("m",&m,"m/F");tp->Branch("dcap",&dcap,"dcap/F");tp->Branch("dcapi",&dcapi,"dcapi/F");
  tp->Branch("ldl",&ldl,"ldl/F");tp->Branch("L",&L,"L/F");tp->Branch("chi2",&chi2,"chi2/F");tp->Branch("topo",&topo,"topo/F");tp->Branch("dd",&dd,"dd/F");
  tp->Branch("dpvL",&dpvL,"dpvL/F");tp->Branch("cosp",&cosp,"cosp/F");tp->Branch("vlls",&vlls,"vlls/F");tp->Branch("dV",&dV,"dV/F");tp->Branch("dPV",&dPV,"dPV/F");
  tp->Branch("pHe",&pHe,"pHe/F");tp->Branch("pL",&pL,"pL/F");
  TH1D* hN=new TH1D("hN","counters",10,0,10);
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
      t->GetEntry(i); if(cent9<2||cent9>8) continue; hN->Fill(0); cent=cent9;
      const TVector3 pv(pvx,pvy,pvz); const long cls=cent9*1000+long(std::floor(pvz));
      std::vector<int> heIdx; std::vector<TLorentzVector> he4;
      for(size_t h=0;h<he4P->size();h++){TLorentzVector p4;p4.SetVectM((*he4P)[h],mHe); if(p4.Rapidity()<-0.5){heIdx.push_back(h);he4.push_back(p4);}}
      const size_t nl=lamP->size();
      for(size_t l=0;l<nl;l++){
        const float* v=&(*lf)[l*22]; const double* d=&(*ld)[l*4]; m=v[3];
        const int ps=(*lpS)[l],ns=(*lnS)[l]; nhp=(*ti)[ps*10+3]; nhn=(*ti)[ns*10+3];
        dcap=d[0]; dcapi=d[1]; chi2=v[5]; topo=v[6]; dd=v[7]; dpvL=v[8]; L=v[9]; ldl=v[11]; vlls=v[14]; cosp=v[15];
        TLorentzVector lamFix,lamMeas; lamFix.SetVectM((*lamP)[l],mLam); lamMeas.SetVectM((*lamP)[l],m); pL=(*lamP)[l].Mag();
        const TVector3 vtx(v[0],v[1],v[2]);
        se=1;
        for(size_t h=0;h<he4.size();h++){
          const int hs=(*he4S)[heIdx[h]]; if(hs==ps||hs==ns){hN->Fill(1);continue;}
          ks=Kstar(lamFix,he4[h]); if(ks>=0.3) continue; Q=(lamMeas+he4[h]).M()-mHe-mLam;
          dV=LineDist((*org)[hs],(*gMom)[hs],vtx); dPV=LineDist((*org)[hs],(*gMom)[hs],pv); pHe=he4[h].P(); tp->Fill();
        }
        se=0; dV=-1; dPV=-1;
        std::deque<HeEntry>& P=pool[cls];
        for(size_t h=0;h<P.size();h++){
          ks=Kstar(lamFix,P[h].p4); if(ks>=0.3) continue; Q=(lamMeas+P[h].p4).M()-mHe-mLam; pHe=P[h].p4.P(); tp->Fill();
        }
      }
      if(!he4.empty()){ std::deque<HeEntry>& P=pool[cls]; for(size_t h=0;h<he4.size();h++){HeEntry e;e.p4=he4[h];P.push_back(e);} while(P.size()>10)P.pop_front(); hN->Fill(2,he4.size()); }
      if(nl) hN->Fill(3,nl);
    }
    delete f; nf++;
  }
  printf("HE5CUT_DONE files=%d pairs=%lld\n",nf,tp->GetEntries()); fo.Write(); fo.Close();
}
