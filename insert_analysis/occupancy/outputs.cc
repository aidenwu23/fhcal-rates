#include "outputs.h"

#include <TCanvas.h>
#include <TGraph.h>
#include <TH1D.h>
#include <TH2D.h>
#include <TLegend.h>
#include <TParameter.h>
#include <TTree.h>

#include <algorithm>
#include <string>
#include <unordered_map>
#include <vector>

namespace rates::insert_analysis {
namespace {
constexpr std::array<double, 2> kPercentiles = {0.95, 0.99};
const std::array<int, 2> kColors = {kBlue + 1, kRed + 1};
const std::array<int, 2> kMarkers = {20, 21};
constexpr std::array<const char*, 2> kPercentileLabels = {"p95", "p99"};

struct ThresholdRates {
  std::array<double, kCoefficients.size()> rates{};
};

// Called when writing one MIP-scan overlay canvas.
void draw_overlay(TDirectory* dir,
                  const char* canvas_name,
                  const char* title,
                  const char* graph_prefix,
                  const char* y_title,
                  double y_min,
                  double y_max,
                  const std::array<ThresholdRates, 2>& percentile_values) {
  dir->cd();

  TCanvas canvas(canvas_name, title, 1000, 800);
  canvas.SetGrid();

  auto* frame = canvas.DrawFrame(kCoefficients.front(), y_min, kCoefficients.back(), y_max);
  frame->SetTitle(title);
  frame->GetXaxis()->SetTitle("MIP coefficient");
  frame->GetYaxis()->SetTitle(y_title);
  frame->SetStats(false);

  TLegend legend(0.65, 0.72, 0.88, 0.88);
  legend.SetBorderSize(0);
  legend.SetFillStyle(0);
  legend.SetTextSize(0.04);

  std::array<TGraph, 2> graphs = {
      TGraph(static_cast<int>(kCoefficients.size()), kCoefficients.data(), percentile_values[0].rates.data()),
      TGraph(static_cast<int>(kCoefficients.size()), kCoefficients.data(), percentile_values[1].rates.data())};

  // Draw one curve per requested percentile.
  for (int i = static_cast<int>(kPercentiles.size()) - 1; i >= 0; --i) {
    graphs[i].SetName((std::string(graph_prefix) + "_" + kPercentileLabels[i]).c_str());
    graphs[i].SetLineColor(kColors[i]);
    graphs[i].SetMarkerColor(kColors[i]);
    graphs[i].SetMarkerStyle(kMarkers[i]);
    graphs[i].SetLineWidth(2);
    graphs[i].Draw("LP SAME");
    legend.AddEntry(&graphs[i], kPercentileLabels[i], "lp");
  }

  legend.Draw();
  canvas.Write();
  for (auto& graph : graphs) graph.Write();
}

void write_histogram(TDirectory* directory, TH1& histogram, const char* canvas_name, bool spatial = false) {
  directory->cd();
  histogram.SetStats(false);
  histogram.Write();
  TCanvas canvas(canvas_name, histogram.GetTitle(), 1000, 800);
  if (spatial) {
    histogram.Draw("colz");
  } else {
    histogram.Draw("hist");
  }
  canvas.Write();
}
}  // namespace

Outputs::Outputs() {
  // Enumerate the physical tiles from forward_insert.xml and InsertCalorimeter_geo.cpp.
  // Readout: system:8,side:1,layer:8,slice:7,x:32:-16,y:-16.
  // System 115 and sensitive slice 5 are fixed by the current compact geometry.
  const rates::HcalEndcapPInsertCellIDDecoder decoder;
  constexpr std::array<int, 12> right_tiles_per_row = {8, 8, 4, 3, 2, 2, 2, 2, 3, 4, 8, 8};
  constexpr std::array<int, 12> left_tiles_per_row = {4, 4, 4, 3, 3, 2, 2, 3, 3, 4, 4, 4};
  for (int side = 0; side < 2; ++side) {
    for (int layer = 1; layer <= kNLayers; ++layer) {
      for (int row = 0; row < 12; ++row) {
        int tiles_in_row = right_tiles_per_row[row];
        if (side == 1) {
          tiles_in_row = left_tiles_per_row[row];
        }
        for (int column = 0; column < tiles_in_row; ++column) {
          std::uint64_t cell_id = 115ULL;
          cell_id |= static_cast<std::uint64_t>(side) << 8;
          cell_id |= static_cast<std::uint64_t>(layer) << 9;
          cell_id |= 5ULL << 17;
          cell_id |= static_cast<std::uint64_t>(column) << 32;
          cell_id |= static_cast<std::uint64_t>(row) << 48;
          auto& stats = channels[cell_id];
          stats.cell = decoder.cell(cell_id);
          const auto position = decoder.position_new(cell_id);
          stats.x_mm = position.x_mm;
          stats.y_mm = position.y_mm;
        }
      }
    }
  }
}

void accumulate_event(Outputs& outputs,
                      const edm4hep::SimCalorimeterHitCollection& hits,
                      const rates::HcalEndcapPInsertCellIDDecoder& decoder) {
  struct EventTile {
    double energy_gev = 0.0;
    int hit_count = 0;
  };
  std::unordered_map<std::uint64_t, EventTile> event_tiles;
  for (const auto& hit : hits) {
    const auto cell_id = static_cast<std::uint64_t>(hit.getCellID());
    const auto cell = decoder.cell(cell_id);
    if (cell.layer < 1 || cell.layer > kNLayers) continue;
    if (outputs.channels.find(cell_id) == outputs.channels.end()) {
      auto& stats = outputs.channels[cell_id];
      stats.cell = cell;
      const auto position = decoder.position_new(cell_id);
      stats.x_mm = position.x_mm;
      stats.y_mm = position.y_mm;
    }
    auto& tile = event_tiles[cell_id];
    tile.energy_gev += hit.getEnergy();
    ++tile.hit_count;
  }

  std::array<int, kNLayers + 1> event_hits{};
  for (const auto& [cell_id, tile] : event_tiles) {
    auto& stats = outputs.channels[cell_id];
    for (std::size_t threshold = 0; threshold < kCoefficients.size(); ++threshold) {
      const double threshold_energy_gev = kCoefficients[threshold] * kTileMipGeV;
      if (tile.energy_gev <= threshold_energy_gev) continue;
      ++stats.pass_counts[threshold];
    }
    const double nominal_threshold_gev = kCoefficients[kNominalThresholdIndex] * kTileMipGeV;
    if (tile.energy_gev <= nominal_threshold_gev) continue;
    stats.total_hits += tile.hit_count;
    event_hits[stats.cell.layer - 1] += tile.hit_count;
    event_hits[kNLayers] += tile.hit_count;
  }
  for (int layer = 0; layer <= kNLayers; ++layer) {
    ++outputs.hits_per_event[layer][event_hits[layer]];
  }
}

void write_output(TFile& output, const Outputs& outputs, std::uint64_t n_events) {
  const double total_time_sec = static_cast<double>(n_events) * kEventWindowSec;
  auto* parent = output.mkdir("physical_tiles");
  auto* hit_directory = parent->mkdir("channel_hit_rate");
  auto* data_directory = parent->mkdir("channel_data_rate");
  auto* xy_directory = parent->mkdir("xy");
  auto* event_directory = parent->mkdir("hits_per_event");

  // Keep cell IDs in a table so every rate remains traceable to a physical tile.
  parent->cd();
  TTree channels("channels", "Physical insert tile rates at 0.5 MIP");
  ULong64_t cell_id = 0, passing_events = 0, total_hits = 0;
  int side = 0, layer = 0, column = 0, row = 0;
  double x_mm = 0.0, y_mm = 0.0, hit_rate_hz = 0.0, data_rate_gbps = 0.0;
  channels.Branch("cell_id", &cell_id);
  channels.Branch("passing_events", &passing_events);
  channels.Branch("total_hits", &total_hits);
  channels.Branch("side", &side);
  channels.Branch("layer", &layer);
  channels.Branch("column", &column);
  channels.Branch("row", &row);
  channels.Branch("x_mm", &x_mm);
  channels.Branch("y_mm", &y_mm);
  channels.Branch("hit_rate_hz", &hit_rate_hz);
  channels.Branch("data_rate_gbps", &data_rate_gbps);
  for (const auto& [id, stats] : outputs.channels) {
    cell_id = id;
    passing_events = stats.pass_counts[kNominalThresholdIndex];
    total_hits = stats.total_hits;
    side = stats.cell.side;
    layer = stats.cell.layer;
    column = stats.cell.x;
    row = stats.cell.y;
    x_mm = stats.x_mm;
    y_mm = stats.y_mm;
    hit_rate_hz = static_cast<double>(stats.pass_counts[kNominalThresholdIndex]) / total_time_sec;
    data_rate_gbps = hit_rate_hz * kChannelPayloadBits / 1.0e9;
    channels.Fill();
  }
  channels.Write();
  TParameter<Long64_t>("n_events", static_cast<Long64_t>(n_events)).Write();

  // Match the per-layer and inclusive layout used by the LFHCAL analysis.
  for (int group = 0; group <= kNLayers; ++group) {
    const bool sum_all_layers = group == kNLayers;
    std::string name = "sum_layers";
    if (!sum_all_layers) {
      name = "layer" + std::to_string(group + 1);
    }
    TH1D hit_rate(("h_" + name + "_hit_rate").c_str(), (name + ";rate [Hz/tile];tiles").c_str(), 200, 0.0, 5.0e4);
    TH1D data_rate(("h_" + name + "_data_rate").c_str(), (name + ";data rate [Gb/s/tile];tiles").c_str(), 200, 0.0, 0.01);
    for (const auto& [id, stats] : outputs.channels) {
      (void)id;
      if (!sum_all_layers && stats.cell.layer != group + 1) continue;
      const double rate = static_cast<double>(stats.pass_counts[kNominalThresholdIndex]) / total_time_sec;
      hit_rate.Fill(rate);
      data_rate.Fill(rate * kChannelPayloadBits / 1.0e9);
    }
    write_histogram(hit_directory, hit_rate, ("c_" + name + "_hit_rate").c_str());
    write_histogram(data_directory, data_rate, ("c_" + name + "_data_rate").c_str());

    auto* event_layer_directory = event_directory->mkdir(name.c_str());
    TH1D hits("h_hits_evt", (name + ";hits/event;Events").c_str(), 200, 0.0, 2000.0);
    for (const auto& [count, events] : outputs.hits_per_event[group]) {
      hits.Fill(count, static_cast<double>(events));
    }
    hits.SetEntries(static_cast<double>(n_events));
    write_histogram(event_layer_directory, hits, "c_hits_evt");

    // Tile-index maps preserve the physical layout without spatial rebinning.
    auto* xy_layer_directory = xy_directory->mkdir(name.c_str());
    for (int tile_side = 0; tile_side < 2; ++tile_side) {
      auto* side_directory = xy_layer_directory->mkdir(tile_side == 0 ? "right" : "left");
      const int columns = tile_side == 0 ? 8 : 4;
      TH2D occupancy("h_occupancy", (name + ";tile column;tile row;fired tile-events/event").c_str(), columns, -0.5, columns - 0.5, 12, -0.5, 11.5);
      TH2D rate("h_rate", (name + ";tile column;tile row;rate [Hz]").c_str(), columns, -0.5, columns - 0.5, 12, -0.5, 11.5);
      for (const auto& [id, stats] : outputs.channels) {
        (void)id;
        if (stats.cell.side != tile_side) continue;
        if (!sum_all_layers && stats.cell.layer != group + 1) continue;
        occupancy.Fill(stats.cell.x, stats.cell.y, static_cast<double>(stats.pass_counts[kNominalThresholdIndex]) / n_events);
        rate.Fill(stats.cell.x, stats.cell.y, static_cast<double>(stats.pass_counts[kNominalThresholdIndex]) / total_time_sec);
      }
      write_histogram(side_directory, occupancy, "c_occupancy", true);
      write_histogram(side_directory, rate, "c_rate", true);
    }
  }

  std::array<ThresholdRates, 2> hit_percentiles;
  std::array<ThresholdRates, 2> data_percentiles;
  for (std::size_t threshold = 0; threshold < kCoefficients.size(); ++threshold) {
    std::vector<double> rates;
    for (const auto& [id, stats] : outputs.channels) {
      (void)id;
      rates.push_back(static_cast<double>(stats.pass_counts[threshold]) / total_time_sec);
    }
    std::sort(rates.begin(), rates.end());
    if (rates.empty()) continue;
    for (std::size_t slot = 0; slot < kPercentiles.size(); ++slot) {
      const auto index = static_cast<std::size_t>(kPercentiles[slot] * (rates.size() - 1));
      hit_percentiles[slot].rates[threshold] = rates[index];
      data_percentiles[slot].rates[threshold] = rates[index] * kChannelPayloadBits / 1.0e9;
    }
  }
  draw_overlay(parent->mkdir("channel_hit_rate_vs_mip"), "c_channel_hit_rate_vs_mip", "Physical insert tile hit rates", "g_channel_hit_rate_vs_mip", "rate [Hz]", 0.0, 5.0e4, hit_percentiles);
  draw_overlay(parent->mkdir("channel_data_rate_vs_mip"), "c_channel_data_rate_vs_mip", "Physical insert tile data rates", "g_channel_data_rate_vs_mip", "data rate [Gb/s]", 0.0, 6.0e-3, data_percentiles);

  auto* side_directory = parent->mkdir("side_data_rate_vs_mip");
  side_directory->cd();
  TCanvas canvas("c_side_data_rate_vs_mip", "Physical insert tile payload by side", 1000, 800);
  auto* frame = canvas.DrawFrame(0.0, 0.0, 1.5, 35.0);
  frame->SetTitle("Physical insert tile payload by side;MIP coefficient;data rate [Gb/s]");
  TLegend legend(0.65, 0.76, 0.88, 0.88);
  std::array<TGraph, 2> graphs;
  for (int tile_side = 0; tile_side < 2; ++tile_side) {
    std::array<std::uint64_t, kCoefficients.size()> side_passes{};
    for (const auto& [id, stats] : outputs.channels) {
      (void)id;
      if (stats.cell.side != tile_side) continue;
      for (std::size_t threshold = 0; threshold < kCoefficients.size(); ++threshold) {
        side_passes[threshold] += stats.pass_counts[threshold];
      }
    }
    std::array<double, kCoefficients.size()> rates{};
    for (std::size_t threshold = 0; threshold < kCoefficients.size(); ++threshold) {
      const double payload_bits = static_cast<double>(side_passes[threshold]) * kChannelPayloadBits;
      rates[threshold] = payload_bits / total_time_sec / 1.0e9;
    }
    graphs[tile_side] = TGraph(static_cast<int>(kCoefficients.size()), kCoefficients.data(), rates.data());
    graphs[tile_side].SetName(tile_side == 0 ? "g_right_data_rate_vs_mip" : "g_left_data_rate_vs_mip");
    graphs[tile_side].SetLineColor(kColors[tile_side]);
    graphs[tile_side].SetMarkerColor(kColors[tile_side]);
    graphs[tile_side].SetMarkerStyle(kMarkers[tile_side]);
    graphs[tile_side].Draw("LP SAME");
    legend.AddEntry(&graphs[tile_side], tile_side == 0 ? "right" : "left", "lp");
    graphs[tile_side].Write();
  }
  legend.Draw();
  canvas.Write();
}
}  // namespace rates::insert_analysis
