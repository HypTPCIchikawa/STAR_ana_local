// Regression check: compare the content (not the bytes) of two ROOT files.
// TH1 (bins, errors, entries), THnSparse (filled bins), TTree (every leaf of every entry), TNamed/TObjString text.
// Usage: root -b -q 'CompareRootContent.C("a.root","b.root")'  -> prints COMPARE_PASS or COMPARE_FAIL
#include "TFile.h"
#include "TDirectory.h"
#include "TKey.h"
#include "TH1.h"
#include "THnSparse.h"
#include "TTree.h"
#include "TLeaf.h"
#include "TNamed.h"
#include "TObjString.h"
#include "TClass.h"
#include <iostream>
#include <set>
#include <string>
#include <cmath>

static int gDiff = 0, gCompared = 0;

static void Report(const std::string& path, const std::string& what) {
  if (gDiff < 50) std::cout << "DIFF " << path << ": " << what << std::endl;
  ++gDiff;
}

static void CompareTree(const std::string& path, TTree* a, TTree* b) {
  if (a->GetEntries() != b->GetEntries()) { Report(path, "entries differ"); return; }
  TObjArray* la = a->GetListOfLeaves();
  TObjArray* lb = b->GetListOfLeaves();
  if (la->GetEntries() != lb->GetEntries()) { Report(path, "leaf count differs"); return; }
  for (Long64_t i = 0; i < a->GetEntries(); ++i) {
    a->GetEntry(i); b->GetEntry(i);
    for (int l = 0; l < la->GetEntries(); ++l) {
      TLeaf* x = (TLeaf*)la->At(l);
      TLeaf* y = (TLeaf*)lb->At(l);
      if (std::string(x->GetName()) != y->GetName()) { Report(path, "leaf names differ"); return; }
      // Per-job random segment identity (TUUID in FemtoLambdaReducedTree.h), not content.
      if (std::string(x->GetName()) == "segmentHigh" || std::string(x->GetName()) == "segmentLow") continue;
      const int n = x->GetLen();
      if (n != y->GetLen()) { Report(path + "/" + x->GetName(), "length differs"); return; }
      for (int k = 0; k < n; ++k) {
        const double u = x->GetValue(k), v = y->GetValue(k);
        if (!(u == v) && !(std::isnan(u) && std::isnan(v))) {
          Report(path + "/" + x->GetName(), Form("entry %lld differs %.10g vs %.10g", i, u, v));
          return;
        }
      }
    }
  }
}

static void CompareDir(const std::string& path, TDirectory* a, TDirectory* b) {
  std::set<std::string> namesA, namesB;
  TIter na(a->GetListOfKeys());
  while (TKey* k = (TKey*)na()) namesA.insert(k->GetName());
  TIter nb(b->GetListOfKeys());
  while (TKey* k = (TKey*)nb()) namesB.insert(k->GetName());
  for (std::set<std::string>::const_iterator it = namesA.begin(); it != namesA.end(); ++it)
    if (!namesB.count(*it)) Report(path + "/" + *it, "only in first file");
  for (std::set<std::string>::const_iterator it = namesB.begin(); it != namesB.end(); ++it)
    if (!namesA.count(*it)) Report(path + "/" + *it, "only in second file");
  for (std::set<std::string>::const_iterator it = namesA.begin(); it != namesA.end(); ++it) {
    if (!namesB.count(*it)) continue;
    const std::string p = path + "/" + *it;
    TObject* oa = a->Get(it->c_str());
    TObject* ob = b->Get(it->c_str());
    if (!oa || !ob) { Report(p, "unreadable"); continue; }
    if (std::string(oa->ClassName()) != ob->ClassName()) { Report(p, "class differs"); continue; }
    ++gCompared;
    if (oa->InheritsFrom(TDirectory::Class())) {
      CompareDir(p, (TDirectory*)oa, (TDirectory*)ob);
    } else if (oa->InheritsFrom(TH1::Class())) {
      TH1* x = (TH1*)oa; TH1* y = (TH1*)ob;
      const int nCells = (x->GetNbinsX() + 2) * (x->GetNbinsY() + 2) * (x->GetNbinsZ() + 2);
      if (x->GetNbinsX() != y->GetNbinsX() || x->GetNbinsY() != y->GetNbinsY() || x->GetNbinsZ() != y->GetNbinsZ()) {
        Report(p, "binning differs"); continue;
      }
      if (x->GetEntries() != y->GetEntries()) Report(p, "entries differ");
      for (int i = 0; i < nCells; ++i)
        if (x->GetBinContent(i) != y->GetBinContent(i) || x->GetBinError(i) != y->GetBinError(i)) {
          Report(p, Form("bin %d differs", i)); break;
        }
    } else if (oa->InheritsFrom(THnSparse::Class())) {
      THnSparse* x = (THnSparse*)oa; THnSparse* y = (THnSparse*)ob;
      if (x->GetNbins() != y->GetNbins() || x->GetEntries() != y->GetEntries()) { Report(p, "filled bins/entries differ"); continue; }
      std::vector<int> idx(x->GetNdimensions());
      for (Long64_t i = 0; i < x->GetNbins(); ++i) {
        const double c = x->GetBinContent(i, &idx[0]);
        if (c != y->GetBinContent(&idx[0])) { Report(p, "bin content differs"); break; }
      }
    } else if (oa->InheritsFrom(TTree::Class())) {
      CompareTree(p, (TTree*)oa, (TTree*)ob);
    } else if (oa->InheritsFrom(TObjString::Class())) {
      if (((TObjString*)oa)->GetString() != ((TObjString*)ob)->GetString()) Report(p, "text differs");
    } else if (oa->InheritsFrom(TNamed::Class())) {
      if (std::string(((TNamed*)oa)->GetTitle()) != ((TNamed*)ob)->GetTitle()) Report(p, "title differs");
    }
  }
}

void CompareRootContent(const char* fileA, const char* fileB) {
  TFile* a = TFile::Open(fileA);
  TFile* b = TFile::Open(fileB);
  if (!a || a->IsZombie() || !b || b->IsZombie()) { std::cout << "COMPARE_FAIL cannot open" << std::endl; return; }
  CompareDir("", a, b);
  std::cout << "compared objects=" << gCompared << " differences=" << gDiff << std::endl;
  std::cout << (gDiff == 0 && gCompared > 0 ? "COMPARE_PASS" : "COMPARE_FAIL") << std::endl;
}
