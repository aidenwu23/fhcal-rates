#include "Geometry.h"
#include "Plotting.h"

#include <TFile.h>
#include <TH1D.h>
#include <TH2D.h>
#include <TParameter.h>
#include <TTree.h>

#include <fstream>
#include <iomanip>
#include <stdexcept>

namespace rates {

void writePlots(const std::filesystem::path& output, const Insert& detector) {
  const Geometry geometry;
  auto file = createOutput(output);
  const double seconds = detector.events * eventSeconds;
  auto* parent = file->mkdir("physical_tiles");
  parent->cd();
  TParameter<Long64_t>("n_events", detector.events).Write();

  // Store tile addresses, positions and readout counts alongside rates.
  TTree channels("channels", "Insert CALOROC channel rates");
  ULong64_t cell_id, passing_events, hits, samples;
  insert::Tile cell;
  Position position;
  double hit_rate_hz, data_rate_gbps;
  channels.Branch("cell_id", &cell_id);
  channels.Branch("passing_events", &passing_events);
  channels.Branch("hits", &hits);
  channels.Branch("samples", &samples);
  channels.Branch("side", &cell.side);
  channels.Branch("layer", &cell.layer);
  channels.Branch("column", &cell.column);
  channels.Branch("row", &cell.row);
  channels.Branch("x_mm", &position.x_mm);
  channels.Branch("y_mm", &position.y_mm);
  channels.Branch("hit_rate_hz", &hit_rate_hz);
  channels.Branch("data_rate_gbps", &data_rate_gbps);

  double sideGbps[2]{};
  std::vector<double> hz[insert::layers + 1], gbps[insert::layers + 1];

  TH2D occupancy[insert::layers + 1][2], rate[insert::layers + 1][2];
  std::string names[insert::layers + 1];

  // Loop over physical layers and their sum.
  for (int layer = 0; layer <= insert::layers; ++layer) {
    names[layer] = layer ? "layer" + std::to_string(layer) : "sum_layers";

    // Loop over both sides to create occupancy and hit rate maps.
    for (int side = 0; side < 2; ++side) {
      const int columns = insert::columns[side][0];
      occupancy[layer][side] = TH2D("h_occupancy", (names[layer] + ";column;row;active tile-events/event").c_str(),
                                     columns, -0.5, columns - 0.5, insert::rows, -0.5, insert::rows - 0.5);
      rate[layer][side] = TH2D("h_rate", (names[layer] + ";column;row;hit rate [Hz]").c_str(),
                                columns, -0.5, columns - 0.5, insert::rows, -0.5, insert::rows - 0.5);
    }
  }

  // Loop over physical tiles.
  for (const auto& [id, tile] : detector.tiles) {
    cell_id = id;
    cell = insert::decode(id);
    position = geometry.position(id);
    passing_events = tile.activeEvents;
    hits = tile.hits;
    samples = tile.samples;
    hit_rate_hz = hits / seconds;
    data_rate_gbps = tile.bits() / seconds / 1e9;
    sideGbps[cell.side] += data_rate_gbps;
    channels.Fill();

    // Loop over the layer sum at index zero and the tile's own layer.
    for (int layer : {0, cell.layer}) {
      hz[layer].push_back(hit_rate_hz);
      gbps[layer].push_back(data_rate_gbps);
      occupancy[layer][cell.side].Fill(cell.column, cell.row, double(passing_events) / detector.events);
      rate[layer][cell.side].Fill(cell.column, cell.row, hit_rate_hz);
    }
  }

  // Write the tile counts and the payload rates for each side and the full insert.
  channels.Write();
  TParameter<double>("right_data_rate_gbps", sideGbps[0]).Write();
  TParameter<double>("left_data_rate_gbps", sideGbps[1]).Write();
  TParameter<double>("total_data_rate_gbps", sideGbps[0] + sideGbps[1]).Write();

  TH1D sides("h_side_data_rate", "Insert payload;side;data rate [Gb/s]", 2, 0, 2);
  sides.GetXaxis()->SetBinLabel(1, "right");
  sides.GetXaxis()->SetBinLabel(2, "left");
  sides.SetBinContent(1, sideGbps[0]);
  sides.SetBinContent(2, sideGbps[1]);
  save(parent, sides);

  auto* hitDir = parent->mkdir("channel_hit_rate");
  auto* dataDir = parent->mkdir("channel_data_rate");
  auto* xy = parent->mkdir("xy");

  // Loop over the combined and individual layer plots.
  for (int layer = 0; layer <= insert::layers; ++layer) {
    const auto& name = names[layer];
    auto* layerDir = xy->mkdir(name.c_str());

    // Loop over sides and save their maps separately.
    for (int side = 0; side < 2; ++side) {
      auto* dir = layerDir->mkdir(side ? "left" : "right");
      save(dir, occupancy[layer][side]);
      save(dir, rate[layer][side]);
    }

    // Combine both sides in the tile rate distributions.
    distribution(hitDir, name + "_hit_rate", name + ";hit rate [Hz/tile];tiles", hz[layer]);
    distribution(dataDir, name + "_data_rate", name + ";data rate [Gb/s/tile];tiles", gbps[layer]);
  }

  // Report full-insert percentiles and side totals in the CSV summary.
  const auto hit = summarize(hz[0]);
  const auto data = summarize(gbps[0]);
  std::ofstream csv(output.parent_path() / "insert_summary.csv");
  if (!csv) throw std::runtime_error("Cannot write insert_summary.csv");
  csv << "p95_hz,p99_hz,p95_gbps,p99_gbps,right_gbps,left_gbps,total_gbps\n"
      << std::setprecision(12) << hit.p95 << ',' << hit.p99 << ',' << data.p95 << ','
      << data.p99 << ',' << sideGbps[0] << ',' << sideGbps[1] << ','
      << sideGbps[0] + sideGbps[1] << '\n';
}

}  // namespace rates
