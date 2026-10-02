#include <TCanvas.h>
#include <TFile.h>
#include <TGraph.h>
#include <TLegend.h>
#include <TMultiGraph.h>
#include <TROOT.h>

#include <podio/Frame.h>
#include <podio/ROOTReader.h>

#include <edm4hep/MCParticle.h>
#include <edm4hep/SimCalorimeterHitCollection.h>

#include "classify_hit.h"
#include "decode_cell_id.h"
#include "utils.h"

#include <array>
#include <cstdint>
#include <cstdlib>
#include <filesystem>
#include <iostream>
#include <string>
#include <string_view>
#include <vector>

namespace fs = std::filesystem;

namespace {

constexpr const char* kHitCollection = "LFHCALHits";
constexpr std::array<const char*, 7> kSources = {
    "DIS", "synrad", "eBrem", "eTouschek", "eCoulomb", "pBeamGas", "other"};
constexpr std::array<int, 7> kColors = {
    kRed + 1, kOrange + 7, kBlue + 1, kGreen + 2, kMagenta + 1, kCyan + 2, kGray + 2};

struct Arguments {
  std::string input_path;
  std::string output_file;
  std::size_t max_files = 0;
};

Arguments parse_arguments(int argc, char* argv[]) {
  Arguments arguments;
  for (int index = 1; index < argc; ++index) {
    const std::string_view option(argv[index]);
    if ((option == "-i" || option == "--input") && index + 1 < argc) {
      arguments.input_path = argv[++index];
    } else if ((option == "-o" || option == "--output") && index + 1 < argc) {
      arguments.output_file = argv[++index];
    } else if (option == "--max-files" && index + 1 < argc) {
      arguments.max_files = std::stoull(argv[++index]);
    } else {
      std::cerr << "Usage: " << argv[0] << " -i INPUT.root|DIR -o OUTPUT.root [--max-files N]\n";
      std::exit(1);
    }
  }
  if (arguments.input_path.empty() || arguments.output_file.empty()) {
    std::cerr << "Usage: " << argv[0] << " -i INPUT.root|DIR -o OUTPUT.root [--max-files N]\n";
    std::exit(1);
  }
  return arguments;
}

}  // namespace

int main(int argc, char* argv[]) {
  gROOT->SetBatch(true);
  const auto arguments = parse_arguments(argc, argv);

  std::vector<fs::path> input_files;
  const fs::path input_path(arguments.input_path);
  if (fs::is_regular_file(input_path) && input_path.extension() == ".root") {
    input_files.push_back(input_path);
  } else {
    input_files = rates::find_root_files(arguments.input_path);
  }
  if (input_files.empty()) {
    std::cerr << "No ROOT files found in " << arguments.input_path << "\n";
    return 1;
  }
  if (arguments.max_files > 0 && input_files.size() > arguments.max_files) {
    input_files.resize(arguments.max_files);
  }

  const rates::LFHCALCellIDDecoder decoder;
  std::array<TGraph, 7> graphs;
  for (std::size_t source = 0; source < kSources.size(); ++source) {
    graphs[source].SetName(kSources[source]);
    graphs[source].SetTitle(kSources[source]);
    graphs[source].SetMarkerStyle(20);
    graphs[source].SetMarkerSize(0.7);
    graphs[source].SetMarkerColorAlpha(kColors[source], 0.8);
  }

  std::uint64_t event_count = 0;
  rates::FileProgress progress(input_files.size(), std::cerr);
  for (const auto& path : input_files) {
    progress.tick();
    podio::ROOTReader reader;
    reader.openFile(path.string());
    const std::size_t entries = reader.getEntries("events");

    for (std::size_t event_index = 0; event_index < entries; ++event_index) {
      auto event_data = reader.readEntry("events", event_index);
      if (!event_data) continue;
      podio::Frame frame(std::move(event_data));
      if (!rates::has_collection(frame, kHitCollection)) continue;
      ++event_count;

      std::array<std::uint64_t, 7> hit_counts{};
      std::array<double, 7> energies{};
      const auto& hits = frame.get<edm4hep::SimCalorimeterHitCollection>(kHitCollection);
      for (const auto& hit : hits) {
        if (decoder.is_passive(static_cast<std::uint64_t>(hit.getCellID()))) continue;

        // Count a hit once for each contributing family; split energy by contribution.
        std::array<bool, 7> present{};
        for (const auto& contribution : hit.getContributions()) {
          if (contribution.getEnergy() <= 0.0) continue;
          const int source = rates::origin_index(contribution.getParticle().getGeneratorStatus());
          present[source] = true;
          energies[source] += contribution.getEnergy();
        }
        for (std::size_t source = 0; source < kSources.size(); ++source) {
          if (present[source]) ++hit_counts[source];
        }
      }

      // Empty families have zero energy and cannot appear on logarithmic axes.
      for (std::size_t source = 0; source < kSources.size(); ++source) {
        if (hit_counts[source] == 0) continue;
        graphs[source].SetPoint(graphs[source].GetN(), static_cast<double>(hit_counts[source]), energies[source]);
      }
    }
  }
  std::cerr << "\n";

  const fs::path output_path(arguments.output_file);
  if (output_path.has_parent_path()) fs::create_directories(output_path.parent_path());
  TFile output(arguments.output_file.c_str(), "RECREATE");
  if (!output.IsOpen()) {
    std::cerr << "Failed to open output " << arguments.output_file << "\n";
    return 1;
  }

  TMultiGraph scatter;
  scatter.SetName("source_scatter");
  scatter.SetTitle("LFHCAL source contributions per event;Hit count per family per event;Total deposited energy per family per event [GeV]");
  TLegend legend(0.14, 0.758, 0.272, 0.89);
  legend.SetBorderSize(0);
  legend.SetFillStyle(0);
  for (std::size_t source = 0; source < kSources.size(); ++source) {
    graphs[source].Write();
    if (graphs[source].GetN() == 0) continue;
    auto* graph = static_cast<TGraph*>(graphs[source].Clone());
    scatter.Add(graph, "P");
    legend.AddEntry(graph, kSources[source], "p");
  }

  TCanvas canvas("source_scatter_canvas", "LFHCAL source contributions", 1000, 800);
  if (scatter.GetListOfGraphs()) {
    canvas.SetLogy();
    scatter.Draw("A");
    legend.Draw();
    canvas.Update();
  }
  scatter.Write();
  canvas.Write();
  output.Close();
  std::cout << "Processed " << event_count << " events\n";
  return 0;
}
