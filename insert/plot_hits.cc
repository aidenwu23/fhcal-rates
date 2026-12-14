/*
./build/insert_plot_hits -i data/sim -o plots/insert/plot_hits.root
*/

#include <TCanvas.h>
#include <TFile.h>
#include <TGraph.h>
#include <TH2D.h>
#include <TLegend.h>

#include <edm4hep/SimCalorimeterHit.h>

#include "Geometry.h"
#include "EventReader.h"
#include "Plotting.h"

#include <array>
#include <exception>
#include <iostream>
#include <string>
#include <unordered_set>

namespace {

constexpr int kMaxLayersToPlot = 4;
constexpr int kFirstLayer = 1;

constexpr double kWindowRadiusMm = 500.0;
const std::array<int, kMaxLayersToPlot> kLayerColors = {kBlue + 1, kRed + 1, kGreen + 2, kMagenta + 1};
constexpr int kLeftMarkerStyle = 21;
constexpr int kRightMarkerStyle = 20;

}  // namespace

int main(int argc, char** argv) try {
  const auto args = rates::parseArguments(argc, argv);
  const rates::Geometry geometry;
  std::unordered_set<rates::CellID> seen;
  TGraph graphs[kMaxLayersToPlot][2];

  // Plot each active tile once across all events.
  rates::forEachInsertHit(args.input, [&](const auto& hit) {
    const auto id = hit.getCellID();
    const auto tile = rates::insert::decode(id);
    const int layer = tile.layer - kFirstLayer;
    if (layer < 0 || layer >= kMaxLayersToPlot) return;
    if (!seen.insert(id).second) return;

    const auto [x, y] = geometry.position(id);
    auto& graph = graphs[layer][tile.side];
    graph.SetPoint(graph.GetN(), x, y);
  });

  auto output = rates::createOutput(args.output);

  // Set the XY window in world coordinates.
  TH2D frame_hist(
      "h_xy_frame",
      "Insert hits;x [mm];y [mm]",
      100,
      -kWindowRadiusMm,
      kWindowRadiusMm,
      100,
      -kWindowRadiusMm,
      kWindowRadiusMm);
  frame_hist.SetStats(false);

  TCanvas canvas("c_insert_hits_xy", "Insert hits", 1000, 900);
  frame_hist.Draw();

  TLegend legend(0.12, 0.62, 0.32, 0.88);
  legend.SetBorderSize(1);
  legend.SetLineColor(kBlack);
  legend.SetFillColor(kWhite);
  legend.SetFillStyle(1001);

  // Distinguish insert sides by marker shape.
  TGraph left_legend_marker;
  left_legend_marker.SetMarkerColor(kBlack);
  left_legend_marker.SetMarkerStyle(kLeftMarkerStyle);
  TGraph right_legend_marker;
  right_legend_marker.SetMarkerColor(kBlack);
  right_legend_marker.SetMarkerStyle(kRightMarkerStyle);
  legend.AddEntry(&left_legend_marker, "left", "p");
  legend.AddEntry(&right_legend_marker, "right", "p");
  legend.AddEntry(static_cast<TObject*>(nullptr), " ", "");

  // Loop over the first four layers and report distinct tile counts.
  for (int i = 0; i < kMaxLayersToPlot; ++i) {
    const int layer = kFirstLayer + i;
    const int count = graphs[i][0].GetN() + graphs[i][1].GetN();
    std::cout << "layer " << layer << ": " << count << " unique cells\n";
    if (!count) continue;

    const auto title = "Layer " + std::to_string(layer);

    // Loop over both sides and draw tile centers in the layer color.
    for (int side = 0; side < 2; ++side) {
      auto& graph = graphs[i][side];
      if (!graph.GetN()) continue;
      graph.SetName(("g_layer" + std::to_string(layer) + "_side" + std::to_string(side)).c_str());
      graph.SetTitle(title.c_str());
      graph.SetMarkerColor(kLayerColors[i]);
      graph.SetLineColor(kLayerColors[i]);
      graph.SetMarkerStyle(side == 0 ? kRightMarkerStyle : kLeftMarkerStyle);
      graph.SetMarkerSize(side == 0 ? 0.8 : 1.0);
      graph.Draw("P SAME");
      graph.Write();
    }
    auto& marker = graphs[i][0].GetN() ? graphs[i][0] : graphs[i][1];
    legend.AddEntry(&marker, title.c_str(), "p");
  }
  std::cout << "layers " << kFirstLayer << "-" << (kFirstLayer + kMaxLayersToPlot - 1)
            << " total: " << seen.size() << " unique cells\n";

  // Save the combined hit map.
  legend.Draw();
  frame_hist.Write();
  canvas.Write();

  return 0;
} catch (const std::exception& error) {
  std::cerr << error.what() << '\n';
  return 1;
}
