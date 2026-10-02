#include <TFile.h>
#include <TH1.h>

#include <podio/Frame.h>
#include <podio/ROOTReader.h>

#include <edm4hep/SimCalorimeterHitCollection.h>

#include "core/rate_outputs.h"
#include "core/event_channels.h"
#include "utils.h"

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

struct Arguments {
  std::string input_path;
  std::string output_file;
};

Arguments parse_arguments(int argc, char* argv[]) {
  Arguments arguments;
  // Loop over command-line options and read the input and output paths.
  for (int index = 1; index < argc; ++index) {
    const std::string_view option(argv[index]);
    if ((option == "-i" || option == "--input") && index + 1 < argc) {
      arguments.input_path = argv[++index];
    } else if ((option == "-o" || option == "--output") && index + 1 < argc) {
      arguments.output_file = argv[++index];
    } else {
      std::cerr << "Usage: " << argv[0] << " -i INPUT.root|DIR -o OUTPUT.root\n";
      std::exit(1);
    }
  }
  if (arguments.input_path.empty() || arguments.output_file.empty()) {
    std::cerr << "Usage: " << argv[0] << " -i INPUT.root|DIR -o OUTPUT.root\n";
    std::exit(1);
  }
  return arguments;
}

}  // namespace

int main(int argc, char* argv[]) {
  TH1::AddDirectory(false);
  const auto arguments = parse_arguments(argc, argv);

  // Collect input files and prepare the shared rate accumulators.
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

  const rates::LFHCALCellIDDecoder decoder;
  rates::lfhcal_analysis::RateOutputs outputs;
  rates::lfhcal_analysis::initialize_outputs(outputs);
  std::uint64_t event_count = 0;
  rates::FileProgress progress(input_files.size(), std::cerr);

  // Loop over files and read each event once.
  for (const auto& path : input_files) {
    progress.tick();
    podio::ROOTReader reader;
    reader.openFile(path.string());
    const std::size_t entries = reader.getEntries("events");

    // Loop over events with LFHCAL hits.
    for (std::size_t event_index = 0; event_index < entries; ++event_index) {
      auto event_data = reader.readEntry("events", event_index);
      if (!event_data) continue;

      podio::Frame frame(std::move(event_data));
      if (!rates::has_collection(frame, kHitCollection)) continue;
      ++event_count;

      // Build channel signals and update all rate outputs.
      const auto& hits = frame.get<edm4hep::SimCalorimeterHitCollection>(kHitCollection);
      const auto event_channels = rates::lfhcal_analysis::build_event_channels(hits, decoder);
      rates::lfhcal_analysis::fill_outputs(outputs, event_channels);
    }
  }
  std::cerr << "\n";

  if (event_count == 0) {
    std::cerr << "No events with " << kHitCollection << " found\n";
    return 1;
  }

  // Write rate plots and the source-separated CSV summary.
  const fs::path output_path(arguments.output_file);
  if (output_path.has_parent_path()) fs::create_directories(output_path.parent_path());
  TFile output(arguments.output_file.c_str(), "RECREATE");
  if (!output.IsOpen()) {
    std::cerr << "Failed to open output " << arguments.output_file << "\n";
    return 1;
  }
  rates::lfhcal_analysis::write_outputs(output, outputs, decoder, event_count);
  output.Close();
  rates::lfhcal_analysis::source_rate_summary::write_source_rate_summary(
      output_path.parent_path() / "rate_summary.csv", outputs.source_channel_rates, event_count);
  return 0;
}
