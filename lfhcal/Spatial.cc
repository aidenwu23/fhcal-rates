#include "Geometry.h"
#include "Plotting.h"

#include <TDirectory.h>
#include <TH1D.h>
#include <TH2D.h>

namespace rates {

void writeSpatial(TDirectory* parent, const LFHCal& detector, const Geometry& geometry) {
  auto* xy = parent->mkdir("xy")->mkdir("all");
  auto* yz = parent->mkdir("yz")->mkdir("all");
  yz->mkdir("hists");
  const double seconds = detector.events * eventSeconds;
  constexpr int layers = lfhcal::layers;

  // Create the central slice and its Y projection with 50 mm bins.
  TH2D slice("h_occupancy", "Central X slice;readout layer;y [mm];active events/event/channel",
             layers, -0.5, layers - 0.5, 120, -3000, 3000);
  TH2D sliceRate("h_rate", "Central X slice;readout layer;y [mm];hit rate [Hz/channel]",
                 layers, -0.5, layers - 0.5, 120, -3000, 3000);
  TH2D counts("counts", "", layers, -0.5, layers - 0.5, 120, -3000, 3000);
  TH1D projection("h_occupancy_y", "Central X slice;y [mm];active events/event/channel",
                  120, -3000, 3000);
  TH1D rows("rows", "", 120, -3000, 3000);

  TDirectory* directories[layers + 1];
  TH2D occupancy[layers + 1], rate[layers + 1];

  // Loop over readout layers and their sum to create the XY maps.
  for (int i = 0; i <= layers; ++i) {
    const auto name = i == layers ? "sum_layers" : "layer" + std::to_string(i + 1);
    directories[i] = xy->mkdir(name.c_str());
    directories[i]->mkdir("hists");
    occupancy[i] = TH2D("h_occupancy", (name + ";x [mm];y [mm];active channel-events/event").c_str(),
                        120, -3000, 3000, 120, -3000, 3000);
    rate[i] = TH2D("h_rate", (name + ";x [mm];y [mm];hit rate [Hz]").c_str(),
                   120, -3000, 3000, 120, -3000, 3000);
  }

  // Loop over observed channels.
  for (const auto& [id, channel] : detector.channels) {
    const int layer = lfhcal::layer(id);
    const auto [x, y] = geometry.position(id);
    const double fraction = double(channel.activeEvents) / detector.events;
    const double hz = channel.hits / seconds;

    // Fill the layer map and the sum over layers.
    occupancy[layer].Fill(x, y, fraction);
    rate[layer].Fill(x, y, hz);
    occupancy[layers].Fill(x, y, fraction);
    rate[layers].Fill(x, y, hz);

    // Select the central X slice using the unrounded position.
    if (x < -400 || x > 300) continue;
    slice.Fill(layer, y, fraction);
    sliceRate.Fill(layer, y, hz);
    counts.Fill(layer, y);
    projection.Fill(y, fraction);
    rows.Fill(y);
  }

  // Loop over XY maps and save occupancy and hit rates.
  for (int i = 0; i <= layers; ++i) {
    save(directories[i], occupancy[i]);
    save(directories[i], rate[i]);
  }

  // Average over the observed channels in each spatial bin.
  slice.Divide(&counts);
  sliceRate.Divide(&counts);
  projection.Divide(&rows);
  save(yz, slice);
  save(yz, sliceRate);
  save(yz, projection);
}

}  // namespace rates
