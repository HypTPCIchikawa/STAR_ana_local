// 2026-12-18 study macro (not production): He4 YLab > -0.5 (k*, m_ppi, cent9) spectra for Method 5/6, built as
// all-Y (true/hKstarMass_4He_CentBin*, mix/hKstarMass_Mixed_4He_CentBin*) minus strict low-Y (hKstarMassVsCent*_YLabBelow).
// Closure: for every file, k* bin and cent9 bin, the mass projection of the difference must equal
// hKstar{SE,ME}VsCent_lambda_he4_YLabAbove exactly (i.e. no pair outside Below/Above, e.g. invalid y or y = -0.5).
// Output layout is the same as MakeLowYMethod6Input.C, so ExtractPurityFitReview.C reads it unchanged.
#include "TFile.h"
#include "TH2.h"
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
namespace highYMethod6 {
void Check(bool v,const std::string& e){ if(!v) throw std::runtime_error(e); }
}
void MakeHighYMethod6Input(const char* list,const char* output){
  using namespace highYMethod6;
  try{
    std::ifstream files(list); std::string path; std::set<std::string> used;
    std::unique_ptr<TH3D> sums[2]; const char* modes[]={"SE","ME"};
    double maxDiff=0; long nfile=0;
    while(std::getline(files,path)){
      Check(used.insert(path).second,"duplicate input ROOT "+path);
      std::unique_ptr<TFile> f(TFile::Open(path.c_str(),"READ"));
      Check(f.get()&&!f->IsZombie()&&!f->TestBit(TFile::kRecovered),"cannot read "+path);
      const TNamed* status=dynamic_cast<TNamed*>(f->Get("FemtoLambdaRunStatus"));
      const TParameter<int>* ep=dynamic_cast<TParameter<int>*>(f->Get("FemtoLambdaPairEpdBinCount"));
      const TParameter<double>* thr=dynamic_cast<TParameter<double>*>(f->Get("he4RapiditySplitYLabThreshold"));
      Check(status&&std::string(status->GetTitle())=="completed"&&ep&&ep->GetVal()==8&&thr&&thr->GetVal()==-.5,"unexpected replay conditions "+path);
      for(int i=0;i<2;++i){
        TH3D* low=dynamic_cast<TH3D*>(f->Get(Form("hKstarMassVsCent%s_lambda_he4_YLabBelow",modes[i])));
        TH2* above=dynamic_cast<TH2*>(f->Get(Form("hKstar%sVsCent_lambda_he4_YLabAbove",modes[i])));
        Check(low&&above,"missing low-Y mass or high-Y yields "+path);
        std::unique_ptr<TH3D> hi(static_cast<TH3D*>(low->Clone(Form("highY_%s",modes[i])))); hi->SetDirectory(0); hi->Reset();
        if(!hi->GetSumw2N()) hi->Sumw2();
        for(int c=0;c<9;++c){
          TH2* all=dynamic_cast<TH2*>(f->Get(Form("%s/hKstarMass_%s4He_CentBin%d",i?"mix":"true",i?"Mixed_":"",c)));
          Check(all,"missing all-Y mass "+path);
          Check(all->GetNbinsX()==low->GetNbinsX()&&all->GetNbinsY()==low->GetNbinsY()&&
                std::fabs(all->GetXaxis()->GetXmax()-low->GetXaxis()->GetXmax())<1e-9&&std::fabs(all->GetYaxis()->GetXmin()-low->GetYaxis()->GetXmin())<1e-9,"axis mismatch "+path);
          for(int k=0;k<=all->GetNbinsX()+1;++k){
            double proj=0;
            for(int m=0;m<=all->GetNbinsY()+1;++m){
              const double d=all->GetBinContent(k,m)-low->GetBinContent(k,m,c+1);
              Check(d>-0.5,Form("negative high-Y count k=%d m=%d c=%d %s",k,m,c,path.c_str()));
              hi->SetBinContent(k,m,c+1,d); hi->SetBinError(hi->GetBin(k,m,c+1),std::sqrt(std::max(d,0.)));
              proj+=d;
            }
            const double ref=above->GetBinContent(k,c+1);
            maxDiff=std::max(maxDiff,std::fabs(proj-ref));
            Check(std::fabs(proj-ref)<0.5,Form("high-Y closure %s k=%d c=%d: all-low %.0f vs Above %.0f %s",modes[i],k,c,proj,ref,path.c_str()));
          }
        }
        if(!sums[i].get()){ sums[i].reset(static_cast<TH3D*>(hi->Clone(Form("method6hy_%s",modes[i])))); sums[i]->SetDirectory(0); }
        else Check(sums[i]->Add(hi.get()),"cannot add high-Y mass");
      }
      ++nfile;
    }
    Check(files.eof()&&nfile>0,"empty replay list");
    TFile file(output,"CREATE"); Check(!file.IsZombie(),"cannot create output");
    std::unique_ptr<TH1D> mass(sums[0]->ProjectionY("hLambda_InvMass",0,-1,0,-1,"e")); mass->SetDirectory(0); mass->Write();
    TNamed("SourceSelection","He4 YLab > -0.5 (all-Y minus strict low-Y, closed against YLabAbove) for SE and ME; full Lambda mass").Write();
    for(int i=0;i<2;++i){
      TDirectory* dir=file.mkdir(i?"mix":"true"); dir->cd();
      for(int c=0;c<9;++c){
        TH2D* s=new TH2D(Form("hKstarMass_%s4He_CentBin%d",i?"Mixed_":"",c),"He4 YLab > -0.5 pair mass;k* [GeV/c];m(p#pi^{-}) [GeV/c^{2}]",
          sums[i]->GetNbinsX(),sums[i]->GetXaxis()->GetXmin(),sums[i]->GetXaxis()->GetXmax(),sums[i]->GetNbinsY(),sums[i]->GetYaxis()->GetXmin(),sums[i]->GetYaxis()->GetXmax());
        s->Sumw2();
        for(int k=0;k<=sums[i]->GetNbinsX()+1;++k) for(int m=0;m<=sums[i]->GetNbinsY()+1;++m){
          const int g=sums[i]->GetBin(k,m,c+1); s->SetBinContent(k,m,sums[i]->GetBinContent(g)); s->SetBinError(s->GetBin(k,m),sums[i]->GetBinError(g)); }
        s->Write(); delete s;
      }
      std::cout<<modes[i]<<" highY pairs "<<sums[i]->Integral(0,-1,0,-1,0,-1)<<std::endl; file.cd();
    }
    file.Close(); Check(!file.TestBit(TFile::kWriteError),"write error");
    std::cout<<"files "<<nfile<<" maxClosureDiff "<<maxDiff<<std::endl<<"HIGH_Y_METHOD6_INPUT_PASS"<<std::endl;
  } catch(const std::exception& e){ std::cerr<<"HIGH_Y_METHOD6_INPUT_ERROR "<<e.what()<<std::endl; gSystem->Exit(1); }
}
