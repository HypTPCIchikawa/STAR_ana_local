#include "../include/FemtoLambdaPairGeometry.h"
#include <TSystem.h>
#include <TMath.h>
#include <iostream>
#include <limits>
#include <stdexcept>

void test_femto_lambda_pair_geometry() {
  using namespace femto_lambda_pair_geometry;
  try {
    int checks=0;
    const double edges[]={-0.05,-0.049,0.,0.049,0.05};
    for(int i=0;i<5;++i)for(int j=0;j<5;++j) {
      const bool expected=i>0&&i<4&&j>0&&j<4;
      if(InsideRectangle(edges[i],edges[j],0.05,0.05)!=expected)
        throw std::runtime_error("strict AND rectangle boundary mismatch");
      ++checks;
    }
    if(InsideRectangle(std::numeric_limits<double>::quiet_NaN(),0.,0.05,0.05)||
       InsideRectangle(0.,std::numeric_limits<double>::infinity(),0.05,0.05))
      throw std::runtime_error("nonfinite rectangle input accepted");
    checks+=2;
    EventGeometry a,b;a.eventIndex=7;b.eventIndex=8;
    a.points[3].valid=b.points[3].valid=true;
    a.points[3].phi=TMath::Pi()-0.01;b.points[3].phi=-TMath::Pi()+0.01;
    a.points[3].eta=0.02;b.points[3].eta=0.;
    double phi=0.,eta=0.;
    if(!Difference(Find(&a,7,3),Find(&b,8,3),phi,eta)||
       std::fabs(phi+0.02)>1.e-12||eta!=0.02||!InsideRectangle(phi,eta,0.05,0.05))
      throw std::runtime_error("mixed-event point/wrap mismatch");
    ++checks;
    bool refused=false;
    try{Find(&a,8,3);}catch(const std::runtime_error&){refused=true;}
    if(!refused)throw std::runtime_error("wrong-event cache accepted");++checks;
    refused=false;try{Find(&a,7,4);}catch(const std::runtime_error&){refused=true;}
    if(!refused)throw std::runtime_error("missing track cache accepted");++checks;
    b.points[3].valid=false;
    if(Difference(Find(&a,7,3),Find(&b,8,3),phi,eta))
      throw std::runtime_error("unreachable point treated as a valid cut");
    ++checks;
    EventGeometry copy=a;a.Clear();
    if(copy.eventIndex!=7||!copy.points[3].valid||a.eventIndex!=-1||!a.points.empty())
      throw std::runtime_error("pool cache does not own its event points");
    ++checks;
    b.points[3].valid=true;b.points[3].phi=std::numeric_limits<double>::infinity();
    if(Difference(copy.points[3],b.points[3],phi,eta))
      throw std::runtime_error("nonfinite valid-marked point accepted");
    ++checks;
    std::cout<<"PASS lambda pair geometry checks="<<checks<<std::endl;
  } catch(const std::exception& error) {
    std::cerr<<"FAIL lambda pair geometry: "<<error.what()<<std::endl;gSystem->Exit(1);
  }
}
