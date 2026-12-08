void MakeLowYMethod6Input(const char* list,const char* output);

#ifndef __CINT__
#include "TFile.h"
#include "TH2D.h"
#include "TH3D.h"
#include "TNamed.h"
#include "TParameter.h"
#include "TSystem.h"
#include <cmath>
#include <fstream>
#include <iostream>
#include <memory>
#include <set>
#include <stdexcept>
#include <string>

namespace lowYMethod6 {
void Check(bool value,const std::string& error) {
  if(!value)throw std::runtime_error(error);
}
void CloseProjection(const TH3D& mass,const TH2& yields) {
  Check(mass.GetNbinsX()==yields.GetNbinsX()&&mass.GetNbinsZ()==yields.GetNbinsY(),"axis mismatch");
  for(int k=0;k<=mass.GetNbinsX()+1;++k)for(int c=0;c<=mass.GetNbinsZ()+1;++c) {
    double sum=0;
    for(int m=0;m<=mass.GetNbinsY()+1;++m)sum+=mass.GetBinContent(k,m,c);
    Check(sum==yields.GetBinContent(k,c),Form("low-Y mass projection mismatch: k=%d cent=%d",k,c));
  }
}

TH2D* Slice(const TH3D& hist,const char* name,int cent) {
  TH2D* s=new TH2D(name,"Strict low-Y pair mass;k* [GeV/c];m(p#pi^{-}) [GeV/c^{2}]",
    hist.GetNbinsX(),hist.GetXaxis()->GetXmin(),hist.GetXaxis()->GetXmax(),
    hist.GetNbinsY(),hist.GetYaxis()->GetXmin(),hist.GetYaxis()->GetXmax());
  s->SetDirectory(0);s->Sumw2();
  for(int k=0;k<=hist.GetNbinsX()+1;++k)for(int m=0;m<=hist.GetNbinsY()+1;++m) {
    const int global=hist.GetBin(k,m,cent+1);
    s->SetBinContent(k,m,hist.GetBinContent(global));
    s->SetBinError(s->GetBin(k,m),hist.GetBinError(global));
  }
  return s;
}
}

void MakeLowYMethod6Input(const char* list,const char* output) {
  using namespace lowYMethod6;
  try {
    std::ifstream files(list);
    std::string path;
    std::set<std::string> used;
    std::unique_ptr<TH3D> sums[2];
    const char* modes[]={"SE","ME"};
    while(std::getline(files,path)) {
      Check(used.insert(path).second,"duplicate input ROOT "+path);
      std::unique_ptr<TFile> f(TFile::Open(path.c_str(),"READ"));
      Check(f.get()&&!f->IsZombie()&&!f->TestBit(TFile::kRecovered),"cannot read "+path);
      const TNamed* status=dynamic_cast<TNamed*>(f->Get("FemtoLambdaRunStatus"));
      const TParameter<int>* ep=dynamic_cast<TParameter<int>*>(f->Get("FemtoLambdaPairEpdBinCount"));
      const TParameter<double>* threshold=dynamic_cast<TParameter<double>*>(f->Get("he4RapiditySplitYLabThreshold"));
      Check(status&&std::string(status->GetTitle())=="completed"&&ep&&ep->GetVal()==8&&
            threshold&&threshold->GetVal()==-.5,"unexpected replay conditions "+path);
      for(int i=0;i<2;++i) {
        TH3D* h=dynamic_cast<TH3D*>(f->Get(Form("hKstarMassVsCent%s_lambda_he4_YLabBelow",modes[i])));
        TH2* yields=dynamic_cast<TH2*>(f->Get(Form("hKstar%sVsCent_lambda_he4_YLabBelow",modes[i])));
        Check(h&&yields,"missing strict low-Y pair spectrum "+path);
        CloseProjection(*h,*yields);
        if(!sums[i].get()) {
          sums[i].reset(static_cast<TH3D*>(h->Clone(Form("method6_%s",modes[i]))));
          sums[i]->SetDirectory(0);
          if(!sums[i]->GetSumw2N())sums[i]->Sumw2();
        } else Check(sums[i]->Add(h),"cannot add low-Y mass");
      }
    }
    Check(files.eof()&&!used.empty(),"empty replay list");
    TFile file(output,"CREATE");
    Check(!file.IsZombie(),"cannot create projection output");
    // The existing extractor reads this object for its mass axis.
    std::unique_ptr<TH1D> mass(sums[0]->ProjectionY("hLambda_InvMass",0,-1,0,-1,"e"));
    mass->SetDirectory(0);mass->Write();
    TNamed("SourceSelection","Strict physical He4 YLab < -0.5 for both SE and ME; full Lambda mass").Write();
    for(int i=0;i<2;++i) {
      TDirectory* dir=file.mkdir(i?"mix":"true");
      dir->cd();
      for(int c=0;c<9;++c) {
        std::unique_ptr<TH2D> h(Slice(*sums[i],Form("hKstarMass_%s4He_CentBin%d",i?"Mixed_":"",c),c));
        h->Write();
      }
      std::cout<<modes[i]<<" lowY pairs "<<sums[i]->Integral(0,-1,0,-1,0,-1)<<std::endl;
      file.cd();
    }
    file.Close();
    Check(!file.TestBit(TFile::kWriteError),"projection ROOT write error");
    std::cout<<"LOW_Y_METHOD6_INPUT_PASS"<<std::endl;
  } catch(const std::exception& e) {
    std::cerr<<"LOW_Y_METHOD6_INPUT_ERROR "<<e.what()<<std::endl;
    gSystem->Exit(1);
  }
}
#endif
