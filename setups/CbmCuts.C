#include "AnalysisTree/SimpleCut.hpp"
#include "AnalysisTree/Cuts.hpp"
#include "CutsRegistry.hpp"

#include <TMath.h>

int CbmCuts() {
  using namespace AnalysisTree::Version1;

  {
//     const char *branch = "AnaEventHeader";
    std::string branch = "AnaEventHeader";

    std::vector<SimpleCut> cuts;
    SimpleCut vtx_x_cut = RangeCut((branch + ".vtx_x").c_str(), -0.5, 0.5);
    SimpleCut vtx_y_cut = RangeCut((branch + ".vtx_y").c_str(), -0.5, 0.5);
    SimpleCut vtx_z_cut = RangeCut((branch + ".vtx_z").c_str(), -0.03, 0.03);
    SimpleCut vtx_chi2_cut = RangeCut((branch + ".vtx_chi2").c_str(), 0.8, 1.7);

//     const char *cuts_name = "hades/auau/1.23/event_cuts/standard";
    const char *cuts_name = "default1";
//     std::string branch_name = "AnaEventHeader";
    RegisterCuts(cuts_name, Cuts("CbmGoodEvent", {
        vtx_x_cut,
        vtx_y_cut,
        vtx_z_cut,
        vtx_chi2_cut}));
  }

  return 0;
}