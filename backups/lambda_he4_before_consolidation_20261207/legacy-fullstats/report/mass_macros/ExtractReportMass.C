void ExtractReportMass(const char* plan,const char* output);
#ifndef __CINT__
#include "ExtractMassHalfCF.C"
#include <memory>
#include <TNamed.h>

namespace ReportMass {
using namespace MassHalfExtract;
typedef std::vector<std::string> Paths;

void WriteRow(std::ostream& o, const TH1& h, const Settings& s,
              const char* kind, const Group& g, double kmax, bool& first) {
  UniformAxis(h.GetXaxis(), "mass");
  TH2D row("report_single_k_bin", "", 1, 0, 1, h.GetNbinsX(),
           h.GetXaxis()->GetXmin(), h.GetXaxis()->GetXmax());
  row.SetDirectory(0); row.Sumw2();
  std::vector<double> center, count, error;
  for (int b=1;b<=h.GetNbinsX();++b) {
    row.SetBinContent(1,b,h.GetBinContent(b));
    row.SetBinError(row.GetBin(1,b),h.GetBinError(b));
    center.push_back(h.GetXaxis()->GetBinCenter(b));
    count.push_back(h.GetBinContent(b));
    error.push_back(h.GetBinError(b));
  }
  if (!first) o << ",\n";
  first=false;
  o << "{\"kind\":" << Quote(kind) << ",\"cent\":" << Quote(g.id)
    << ",\"kMax\":" << kmax << ",\"massWidth\":";
  Num(o,h.GetXaxis()->GetBinWidth(1));
  o << ",\"mass\":"; Array(o,center);
  o << ",\"counts\":"; Array(o,count);
  o << ",\"errors\":"; Array(o,error);
  o << ",\"fitRow\":";
  WriteFitBin(o,&row,1,0,1,false,s,MakePartition(h.GetXaxis(),s));
  o << '}';
}

std::unique_ptr<TFile> ReadFile(const std::string& path) {
  std::unique_ptr<TFile> f(TFile::Open(path.c_str(),"READ"));
  Require(f.get() && !f->IsZombie() && !f->TestBit(TFile::kRecovered),path);
  return f;
}

void Run(const char* plan,const char* output) {
  std::ifstream list(plan);
  std::ofstream o(output);
  Require(list.good() && o.good(),"can't read plan or create output");
  std::string cut,settings,massSource;
  bool profileFirst=true;
  o << "{\n";
  while (list >> cut >> settings >> massSource) {
    Paths paths(23);
    for (unsigned i=0;i<paths.size();++i) Require(bool(list>>paths[i]),"missing producer ROOT");
    const Settings s=ReadSettings(settings.c_str());
    std::unique_ptr<TFile> m=ReadFile(massSource);
    TH1* mAxis=Histogram(m.get(),"hLambda_InvMass",1);
    TH2* reference=static_cast<TH2*>(Histogram(m.get(),
          Form("true/hKstarMass_4He_CentBin%d",s.groups[0].lo),2));
    std::vector<std::unique_ptr<TFile> > producer;
    for (unsigned i=0;i<paths.size();++i) producer.push_back(ReadFile(paths[i]));
    bool available=true;
    for (unsigned i=0;i<producer.size();++i)
      for (int cent=2;cent<=8;++cent)
        if (!producer[i]->GetKey(Form("hLambda_InvMass_CentBin%d",cent))) available=false;
    std::cout << cut << " inclusive candidate histograms available " << available << std::endl;
    if (!profileFirst) o << ",\n";
    profileFirst=false;
    o << Quote(cut) << ": [\n";
    bool first=true;
    for (unsigned gi=0;gi<s.groups.size();++gi) {
      const Group& g=s.groups[gi];
      if (available) {
        TH1* ref=Histogram(producer[0].get(),Form("hLambda_InvMass_CentBin%d",g.lo),1);
        TH1D inc("report_inclusive_mass","",ref->GetNbinsX(),
                 ref->GetXaxis()->GetXmin(),ref->GetXaxis()->GetXmax());
        inc.SetDirectory(0);inc.Sumw2();
        for (unsigned i=0;i<producer.size();++i)
          for (int cent=g.lo;cent<=g.hi;++cent) {
            TH1* hist=Histogram(producer[i].get(),Form("hLambda_InvMass_CentBin%d",cent),1);
            SameAxis(hist->GetXaxis(),inc.GetXaxis(),"inclusive Lambda axis");
            Require(inc.Add(hist),"inclusive addition failed");
          }
        WriteRow(o,inc,s,"inclusive",g,0.,first);
      }
      for (int mixed=0;mixed<2;++mixed) {
        std::unique_ptr<TH2D> h(GroupedMass(m.get(),g,mixed,1,mAxis->GetXaxis(),reference->GetXaxis()));
        for (int range=0;range<2;++range) {
          const double kmax=range?1.:.3;
          TAxis* k=h->GetXaxis();
          const int firstK=k->FindFixBin(0.+1.e-9);
          const int lastK=k->FindFixBin(kmax-1.e-9);
          Require(Close(k->GetBinLowEdge(firstK),0.)&&Close(k->GetBinUpEdge(lastK),kmax),"k intervals differ");
          std::unique_ptr<TH1D> p(h->ProjectionY("report_pair_mass",firstK,lastK,"e"));
          p->SetDirectory(0);
          WriteRow(o,*p,s,mixed?"ME":"SE",g,kmax,first);
        }
      }
    }
    o << "\n]";
  }
  Require(list.eof()&&!profileFirst,"no complete input plan");
  o << "\n}\n";
  o.close();
  Require(!o.fail(),"couldn't finish JSON");
  std::cout<<"REPORT_MASS_PASS"<<std::endl;
}
}
void ExtractReportMass(const char* plan,const char* output) {
  try { ReportMass::Run(plan,output); }
  catch(const std::exception& e) {
    std::cerr<<e.what()<<std::endl; gSystem->Exit(1);
  }
}

#endif
