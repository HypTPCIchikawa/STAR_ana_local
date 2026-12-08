void ExtractReportCounts(const char*,const char*);
#ifndef __CINT__
#include "TFile.h"
#include "TH2.h"
#include "TH3.h"
#include "TNamed.h"
#include "TParameter.h"
#include "TSystem.h"
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <map>
#include <memory>
#include <set>
#include <stdexcept>
#include <string>
#include <vector>

namespace FullReport {
void need(bool value,const std::string& reason) { if(!value) throw std::runtime_error(reason); }
std::vector<double> edges(const TAxis& x) {
  std::vector<double> e;
  for(int i=1;i<=x.GetNbins()+1;++i)e.push_back(x.GetBinLowEdge(i));
  return e;
}
class Sum {
 public:
  std::vector<double> x,y,z,n,v;
  int dimension=0;
  void add(TH1& h) {
    const int cells=(h.GetNbinsX()+2)*(h.GetNbinsY()+2)*(h.GetDimension()==3?h.GetNbinsZ()+2:1);
    if(!dimension) {
      dimension=h.GetDimension();
      x=edges(*h.GetXaxis()); y=edges(*h.GetYaxis());
      if(dimension==3)z=edges(*h.GetZaxis());
      n.resize(cells);v.resize(cells);
    }
    need(dimension==h.GetDimension()&&x==edges(*h.GetXaxis())&&y==edges(*h.GetYaxis())&&
      (dimension!=3||z==edges(*h.GetZaxis()))&&int(n.size())==cells,"incompatible axis "+std::string(h.GetName()));
    for(size_t i=0;i<n.size();++i) {
      double a=h.GetBinContent(i),e=h.GetBinError(i);
      need(std::isfinite(a)&&a>=0&&std::isfinite(e),"bad bin "+std::string(h.GetName()));
      n[i]+=a;v[i]+=e*e;
    }
  }
  void write(const std::string& key,std::ostream& o) const {
    const int nx=x.size()+1, ny=y.size()+1, nz=dimension==3?z.size()+1:1;
    for(int k=0;k<nz;++k)for(int j=0;j<ny;++j)for(int i=0;i<nx;++i) {
      int a=i+nx*(j+ny*k);
      o<<key<<'\t'<<i<<'\t'<<j<<'\t'<<k<<'\t'<<n.at(a)<<'\t'<<v.at(a)<<'\t'
       <<(i>0&&i<nx-1?x[i-1]:0)<<'\t'<<(i>0&&i<nx-1?x[i]:0)<<'\t'
       <<(j>0&&j<ny-1?y[j-1]:0)<<'\t'<<(j>0&&j<ny-1?y[j]:0)<<'\n';
    }
  }
};
TH1& h(TFile& f,const std::string& name,int dim) {
  TH1* r=dynamic_cast<TH1*>(f.Get(name.c_str()));
  need(r&&r->GetDimension()==dim,"missing histogram "+name+" in "+f.GetName());
  return *r;
}
Long64_t counter(TFile& f,const char* name) {
  auto p=dynamic_cast<TParameter<Long64_t>*>(f.Get(name));
  need(p,"missing event counter "+std::string(name));return p->GetVal();
}
void run(const char* plan,const char* out) {
  TH1::AddDirectory(false);
  std::ifstream source(plan);
  need(bool(source),"cannot read plan");
  std::map<std::string,Sum> sums;
  std::set<std::string> seen;
  std::string id,cohort,path;
  Long64_t n;
  int ep,cut;
  while(source>>id>>cohort>>ep>>cut>>n>>path) {
    need(seen.insert(path).second,"duplicate input "+path);
    TFile f(path.c_str(),"READ");
    need(!f.IsZombie()&&!f.TestBit(TFile::kRecovered),"invalid ROOT "+path);
    auto status=dynamic_cast<TNamed*>(f.Get("FemtoLambdaRunStatus"));
    need(status&&std::string(status->GetTitle())=="completed","incomplete ROOT "+path);
    need(counter(f,"reconstructedEvents")==n&&counter(f,"inputEvents")==n,"wrong event count "+path);
    auto e=dynamic_cast<TParameter<int>*>(f.Get("FemtoLambdaPairEpdBinCount"));
    auto b=dynamic_cast<TParameter<int>*>(f.Get("FemtoLambdaMergingPairCutEnabled"));
    need(e&&e->GetVal()==ep&&((b&&b->GetVal()==cut)||(!b&&!cut)),"wrong EP or cut metadata "+path);
    std::string key=id+"\t"+cohort+"\t";
    for(const std::string mode:{"SE","ME"}) {
      const std::string stem="hKstar"+mode;
      auto& inclusive=h(f,stem+"VsCent_lambda_he4_signal",2);
      sums[key+"all"+'\t'+mode].add(inclusive);
      need(inclusive.GetNbinsX()==200&&inclusive.GetXaxis()->GetXmin()==0&&
           inclusive.GetXaxis()->GetXmax()==1&&inclusive.GetNbinsY()==9,"unexpected signal axes");
      if(!cut&&(ep==1||ep==8)) {
        for(const std::string y:{"Below","Above"})
          sums[key+y+'\t'+mode].add(h(f,stem+"VsCent_lambda_he4_signal_YLab"+y,2));
      }
      if(!cut&&ep==8) {
        for(const std::string label:{"EpdBin","He4YLab"}) {
          auto& p=static_cast<TH3&>(h(f,stem+"Vs"+label+"VsCent_lambda_he4_signal",3));
          need(p.GetNbinsX()==200&&p.GetNbinsY()==8&&p.GetNbinsZ()==9,"unexpected EP/y axes");
          for(int x=0;x<=201;++x)for(int c=0;c<=10;++c) {
            double proj=0;
            for(int y=0;y<=9;++y)proj+=p.GetBinContent(x,y,c);
            need(std::abs(proj-inclusive.GetBinContent(x,c))<1e-7,"EP/y projection mismatch "+path);
          }
          sums[key+label+'\t'+mode].add(p);
        }
      }
    }
    if(!cut&&ep==8)for(const std::string daughter:{"proton","pion"}) {
      std::string name="true/hDphiDeta_"+daughter+"_4He";
      sums[key+daughter+"\tSE"].add(h(f,name,2));
    }
  }
  need(source.eof()&&!seen.empty(),"incomplete plan");
  std::ofstream o(out);
  o<<"case\tcohort\tgroup\tmode\tix\tiy\tiz\tn\tvar\txlo\txhi\tylo\tyhi\n"<<std::setprecision(17);
  for(const auto& p:sums)p.second.write(p.first,o);
  o.close();
  need(bool(o),"output error");
  std::cout<<"FULL_REPORT_COUNTS_PASS "<<seen.size()<<std::endl;
}
}
void ExtractReportCounts(const char* plan,const char* out) {
  try { FullReport::run(plan,out); }
  catch(const std::exception& e) { std::cerr<<e.what()<<std::endl;gSystem->Exit(1); }
}
#endif
