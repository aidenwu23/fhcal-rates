#include "Geometry.h"
#include "Plotting.h"

#include <TCanvas.h>
#include <TFile.h>
#include <TGraph.h>
#include <TH1D.h>
#include <TLegend.h>
#include <TParameter.h>

#include <algorithm>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <numeric>
#include <stdexcept>

namespace rates {

void writeSpatial(TDirectory* parent, const LFHCal& detector, const Geometry& geometry);

namespace {

void multiplicity(TDirectory* dir, const char* name, const char* title, const Multiplicity& counts) {
  const auto bins = counts.empty() ? 1 : counts.rbegin()->first + 1;
  TH1D histogram(name, title, bins, -0.5, bins - 0.5);
  double entries = 0;

  // Loop over multiplicities and assign Poisson errors to their counts.
  for (const auto& [value, count] : counts) {
    histogram.SetBinContent(value + 1, count);
    histogram.SetBinError(value + 1, std::sqrt(count));
    entries += count;
  }

  histogram.SetEntries(entries);
  save(dir, histogram, true);
}

void radialRates(TDirectory* parent, const std::array<std::vector<double>, 30>& bins) {
  auto* dir = parent->mkdir("data_rate_vs_radius");
  auto* graphs = dir->mkdir("graphs");
  std::array<TGraph, 3> curves;

  // Loop over 100 mm radial bins.
  for (std::size_t i = 0; i < bins.size(); ++i) {
    const auto stats = summarize(bins[i]);
    const double radius = (i + 0.5) * 100;
    curves[0].SetPoint(i, radius, stats.mean);
    curves[1].SetPoint(i, radius, stats.p95);
    curves[2].SetPoint(i, radius, stats.p99);
  }

  const char* labels[] = {"mean", "p95", "p99"};
  TCanvas canvas("c_data_rate_vs_radius", "LFHCal chip data rates", 1000, 800);
  TLegend legend(0.72, 0.74, 0.89, 0.89);
  graphs->cd();

  // Loop over p99, p95 and the mean, with p99 setting the vertical scale.
  for (int i = 2; i >= 0; --i) {
    auto& graph = curves[i];
    graph.SetName(("g_" + std::string(labels[i])).c_str());
    graph.SetTitle("LFHCal chip data rates;radius [mm];data rate [Mb/s]");
    graph.SetLineColor(i + 1);
    graph.SetMarkerColor(i + 1);
    graph.SetMarkerStyle(20 + i);
    graph.Draw(i == 2 ? "ALP" : "LP SAME");
    legend.AddEntry(&graph, labels[i], "lp");
    graph.Write();
  }

  legend.Draw();
  dir->cd();
  canvas.Write();
}

void contours(TDirectory* parent, const std::vector<double>& hz, const std::vector<double>& means) {
  auto* dir = parent->mkdir("chip_fired_channels_vs_rate");
  auto* graphs = dir->mkdir("graphs");
  if (hz.empty()) return;

  // Plot mean samples per occupied tick against the occupied tick rate.
  TGraph points(hz.size(), hz.data(), means.data());
  points.SetName("g_fired_channels_vs_rate");
  points.SetMarkerStyle(20);
  const double xmax = 1.1 * *std::max_element(hz.begin(), hz.end());
  const double ymax = 1.1 * *std::max_element(means.begin(), means.end());
  std::array<TGraph, 7> lines;
  TCanvas canvas("c_fired_channels_vs_rate", "LFHCal chip activity", 1000, 800);
  canvas.DrawFrame(0, 0, xmax, ymax, "LFHCal chip activity;occupied ticks/s;mean samples/occupied tick");
  graphs->cd();

  // Loop over bandwidth contours from 5 to 35 Mb/s.
  for (std::size_t i = 0; i < lines.size(); ++i) {
    auto& line = lines[i];
    line.SetName(("g_contour_" + std::to_string(i)).c_str());
    const double bps = (i + 1) * 5e6;

    // Loop over mean sample counts and solve for the occupied tick rate.
    for (int j = 0; j <= 100; ++j) {
      const double samples = j * ymax / 100;
      line.SetPoint(j, bps / (overheadBits + samples * sampleBits), samples);
    }

    line.SetLineColor(17);
    line.SetLineStyle(2);
    line.Draw("L SAME");
    line.Write();
  }

  points.Draw("P SAME");
  points.Write();
  dir->cd();
  canvas.Write();
}

}  // namespace

void writePlots(const std::filesystem::path& output, const LFHCal& detector) {
  const Geometry geometry;
  auto file = createOutput(output);
  auto* parent = file->mkdir("occupancy");
  const double seconds = detector.events * eventSeconds;
  auto* hitDir = parent->mkdir("channel_hit_rate");
  auto* dataDir = parent->mkdir("channel_data_rate");
  auto* central = parent->mkdir("channel_hit_rate_r1000")->mkdir("all");

  // Loop over channel plot directories.
  for (auto* dir : {hitDir, dataDir, central}) dir->mkdir("hists");

  std::vector<double> channelHz, channelMbps;

  // Loop over the 5-sum and 10-sum groups.
  for (int type = 0; type < 2; ++type) {
    const std::string name = type ? "10-sum" : "5-sum";
    const std::string title = "LFHCal " + name;
    std::vector<double> hz, mbps, inner;

    // Loop over observed channels in this group.
    for (const auto& [id, channel] : detector.channels) {
      if (lfhcal::group(id) != type) continue;
      hz.push_back(channel.hits / seconds);
      mbps.push_back(channel.bits() / seconds / 1e6);

      // Keep a separate hit rate distribution within 1 m of the axis.
      const auto [x, y] = geometry.position(id);
      if (std::hypot(x, y) <= 1000) inner.push_back(hz.back());
    }

    // Combine both groups for the detector summary.
    channelHz.insert(channelHz.end(), hz.begin(), hz.end());
    channelMbps.insert(channelMbps.end(), mbps.begin(), mbps.end());

    // Plot rates and active channel counts for this group.
    distribution(hitDir, name + "_hit_rate", title + ";hit rate [Hz/channel];channels", hz, true);
    distribution(dataDir, name + "_data_rate", title + ";data rate [Mb/s/channel];channels", mbps, true);
    distribution(central, name, title + ", R #leq 1 m;hit rate [Hz/channel];channels", inner, true);
    multiplicity(hitDir, ("h_" + name + "_channels_event").c_str(),
                 (title + ";active channels/event;events").c_str(), detector.channelsPerEvent[type]);
  }

  auto* chipHit = parent->mkdir("chip_hit_rate");
  auto* chipData = parent->mkdir("chip_data_rate");
  chipHit->mkdir("hists");
  chipData->mkdir("hists");
  std::vector<double> chipHz, chipMbps, tickHz, means;
  std::array<std::vector<double>, 30> radial;

  // Loop over chips and group their framed data rates by radius.
  for (const auto& [id, chip] : detector.chips) {
    chipHz.push_back(chip.activeEvents / seconds);
    chipMbps.push_back(chip.bits() / seconds / 1e6);

    if (chip.activeTicks) {
      tickHz.push_back(chip.activeTicks / seconds);
      means.push_back(double(chip.samples) / chip.activeTicks);
    }

    const auto [x, y] = geometry.chipCenter(id);
    radial[std::min(29, int(std::hypot(x, y) / 100))].push_back(chipMbps.back());
  }

  // Plot chip rates and multiplicities.
  distribution(chipHit, "hit_rate", "LFHCal;active events/s/chip;chips", chipHz, true);
  distribution(chipData, "data_rate", "LFHCal;data rate [Mb/s/chip];chips", chipMbps, true);
  multiplicity(chipHit, "h_chips_event", "LFHCal;active chips/event;events", detector.chipsPerEvent);
  multiplicity(chipHit, "h_hits_per_active_chip", "LFHCal;hits/active chip/event;chip-events",
               detector.hitsPerActiveChip);

  // Draw bandwidth contours, radial profiles and spatial maps.
  contours(parent, tickHz, means);
  radialRates(parent, radial);
  writeSpatial(parent, detector, geometry);

  // Sum framed chip bandwidth in Gb/s.
  const double total = std::accumulate(chipMbps.begin(), chipMbps.end(), 0.0) / 1000;
  parent->cd();
  TParameter<Long64_t>("n_events", detector.events).Write();
  TParameter<double>("total_data_rate_gbps", total).Write();

  // Summarize channel and chip rates across all layers.
  std::ofstream csv(output.parent_path() / "rate_summary.csv");
  if (!csv) throw std::runtime_error("Cannot write rate_summary.csv");
  csv << "metric,mean,p95,p99\n" << std::setprecision(12);
  const auto row = [&](const char* name, const Summary& stats) {
    csv << name << ',' << stats.mean << ',' << stats.p95 << ',' << stats.p99 << '\n';
  };
  row("channel_hz", summarize(channelHz));
  row("channel_mbps", summarize(channelMbps));
  row("chip_active_events_hz", summarize(chipHz));
  row("chip_mbps", summarize(chipMbps));
  csv << "total_gbps," << total << ",,\n";
}

}  // namespace rates
