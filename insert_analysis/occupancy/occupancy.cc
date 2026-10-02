/*

./build/insert_occupancy -i data/bkg_july -o insert_plots/occupancy.root
./build/insert_occupancy -i data/bkg_july_minbias -o insert_plots/occupancy_minbias.root

*/

#include <TFile.h>
#include <TH1.h>
#include <TStyle.h>

#include <podio/Frame.h>
#include <podio/ROOTReader.h>

#include <edm4hep/SimCalorimeterHitCollection.h>

#include "decode_cell_id.h"
#include "outputs.h"
#include "input.h"

#include <filesystem>
#include <iostream>
#include <string>

namespace fs = std::filesystem;

// ----------------------------------------------------------------------------------
// Main.
// ----------------------------------------------------------------------------------
int main(int argc, char* argv[]) {
  TH1::AddDirectory(false);
  gStyle->SetTitleFontSize(0.04);
  gStyle->SetTitleW(0.8);

  // Expand either one ROOT file or an input directory into the files to process.
  const auto args = rates::insert_analysis::parse_args(argc, argv);
  const auto input_files = rates::insert_analysis::input_files(args.input_dir);
  if (input_files.empty()) {
    std::cerr << "No ROOT files found in " << args.input_dir << "\n";
    return 1;
  }

  fs::path output_path = args.output_file;
  if (output_path.has_parent_path()) fs::create_directories(output_path.parent_path());

  // Decode the physical tile identity and center.
  const rates::HcalEndcapPInsertCellIDDecoder decoder;

  rates::insert_analysis::Outputs outputs;

  std::string insert_collection_name;
  std::uint64_t n_events = 0;
  rates::FileProgress progress(input_files.size(), std::cerr);

  // Loop over all input files.
  for (const auto& path : input_files) {
    progress.tick();

    podio::ROOTReader reader;
    reader.openFile(path.string());
    const std::size_t total_events = reader.getEntries("events");

    // Loop over all events in this file.
    for (std::size_t event_index = 0; event_index < total_events; ++event_index) {
      auto event_data = reader.readEntry("events", event_index);
      if (!event_data) continue;

      podio::Frame frame(std::move(event_data));
      // Find the insert collection once, then require it in every later event.
      if (insert_collection_name.empty()) {
        insert_collection_name = rates::insert_analysis::find_insert_collection(frame);
      }
      if (insert_collection_name.empty() || !rates::has_collection(frame, insert_collection_name)) continue;
      ++n_events; // Count events that contribute to the rate normalization.

      const auto& hits = frame.get<edm4hep::SimCalorimeterHitCollection>(insert_collection_name);
      rates::insert_analysis::accumulate_event(outputs, hits, decoder);

    }
  }
  std::cerr << "\n";

  // Write physical-tile products after the full sample is accumulated.
  if (n_events == 0) {
    std::cerr << "Failed to find events with an insert hit collection\n";
    return 1;
  }

  TFile output(args.output_file.c_str(), "RECREATE");
  if (!output.IsOpen()) {
    std::cerr << "Failed to open output " << args.output_file << "\n";
    return 1;
  }

  rates::insert_analysis::write_output(output, outputs, n_events);

  output.Close();
  return 0;
}
