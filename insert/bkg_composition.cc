/*
./build/insert_bkg_composition -i data/sim -o plots/insert/bkg_composition.root
*/

#include <TCanvas.h>
#include <TFile.h>
#include <TH1.h>
#include <TH1D.h>
#include <TLegend.h>

#include <edm4hep/CaloHitContribution.h>
#include <edm4hep/MCParticle.h>
#include <edm4hep/SimCalorimeterHit.h>

#include "classify_hit.h"
#include "utils.h"
#include "EventReader.h"
#include "Plotting.h"

#include <algorithm>
#include <array>
#include <exception>
#include <iostream>
#include <string>
#include <vector>

namespace {

struct OriginInfo {
  const char* label;
  int color;
};

constexpr std::array<OriginInfo, 7> kOrigins = {{
    {"DIS", kBlack},
    {"synrad", kRed + 1},
    {"eBrem", kBlue + 1},
    {"eTouschek", kMagenta + 1},
    {"eCoulomb", kGreen + 2},
    {"pBeamGas", kOrange + 7},
    {"other", kGray + 2},
}};

void style(TH1D* hist, int color) {
  hist->SetLineColor(color);
  hist->SetMarkerColor(color);
  hist->SetLineWidth(2);
  hist->SetStats(false);
}

}  // namespace

int main(int argc, char** argv) try {
  TH1::AddDirectory(false);
  const auto args = rates::parseArguments(argc, argv);
  std::vector<TH1D> hists;
  hists.reserve(kOrigins.size());
  const auto edges = rates::log_edges(260, 1e-10, 10.0);

  // Loop over sources and create one energy spectrum per source.
  for (const auto& origin : kOrigins) {
    const std::string name = std::string("h_edep_hit_") + origin.label;
    hists.emplace_back(name.c_str(), "Insert hit origin;E_{dep} [GeV];Hits", 260, edges.data());
    style(&hists.back(), origin.color);
  }

  // Group energy deposits within each simulated insert hit.
  rates::forEachInsertHit(args.input, [&](const auto& hit) {
    std::array<double, kOrigins.size()> energy{};

    // Loop over contributions and sum positive energy deposits by source.
    for (const auto& contribution : hit.getContributions()) {
      if (contribution.getEnergy() <= 0) continue;
      const int origin = rates::origin_index(contribution.getParticle().getGeneratorStatus());
      energy[origin] += contribution.getEnergy();
    }

    // Loop over sources and fill each contributing spectrum once per hit.
    for (std::size_t i = 0; i < energy.size(); ++i) {
      if (energy[i] > 0) hists[i].Fill(energy[i]);
    }
  });

  auto output = rates::createOutput(args.output);

  TCanvas canvas("c_edep_hit", "Insert hit origin", 1000, 800);
  canvas.SetLogx();
  canvas.SetLogy();

  TLegend legend(0.66, 0.62, 0.88, 0.88);
  legend.SetBorderSize(1);

  double max_value = 0.0;

  // Loop over spectra to find the common vertical scale.
  for (const auto& hist : hists) {
    max_value = std::max(max_value, hist.GetMaximum());
  }

  // Loop over source spectra and overlay them on the same axes.
  for (std::size_t i = 0; i < hists.size(); ++i) {
    auto* hist = &hists[i];
    hist->SetMinimum(0.5);
    if (max_value > 0.0) hist->SetMaximum(max_value * 5.0);
    hist->Write();
    hist->Draw(i == 0 ? "hist" : "hist same");
    legend.AddEntry(hist, kOrigins[i].label, "l");
  }

  legend.Draw();
  canvas.Write();
  return 0;
} catch (const std::exception& error) {
  std::cerr << error.what() << '\n';
  return 1;
}
