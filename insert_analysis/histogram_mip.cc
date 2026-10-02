/*

./build/insert_histogram_mip -i data/mu-_10GeV_insert_100k.edm4hep.root -o insert_plots/histogram_mip.root

4e-4 GeV = MIP
*/

#include <TCanvas.h>
#include <TFile.h>
#include <TH1.h>
#include <TH1D.h>

#include <podio/Frame.h>
#include <podio/ROOTReader.h>

#include <edm4hep/SimCalorimeterHitCollection.h>

#include "decode_cell_id.h"
#include "input.h"

#include <cstdint>
#include <filesystem>
#include <iostream>
#include <string>

namespace fs = std::filesystem;

namespace {

// ----------------------------------------------------------------------------------
// Constants and structs
// ----------------------------------------------------------------------------------
constexpr int kNBins = 300;
constexpr double kEnergyMinGeV = 0.0;
constexpr double kEnergyMaxGeV = 0.03;

}  // namespace

// ----------------------------------------------------------------------------------
// Main
// ----------------------------------------------------------------------------------
int main(int argc, char* argv[]) {
  TH1::AddDirectory(false);

  // Parse args and expand the input into a file list.
  const auto args = rates::insert_analysis::parse_args(argc, argv);
  const auto files = rates::insert_analysis::input_files(args.input_dir);
  if (files.empty()) {
    std::cerr << "No ROOT files found in " << args.input_dir << "\n";
    return 1;
  }

  // Ensure the output directory exists before any event work starts.
  fs::path output_path = args.output_file;
  if (output_path.has_parent_path()) fs::create_directories(output_path.parent_path());

  // Create the one histogram that will collect every accepted insert hit.
  TH1D hist(
      "h_hit_energy",
      "Insert MIP response;hit energy [GeV];hits",
      kNBins,
      kEnergyMinGeV,
      kEnergyMaxGeV);

  // The decoder is used here as a quick layer filter before filling the spectrum.
  const rates::HcalEndcapPInsertCellIDDecoder decoder;
  std::string collection_name;
  rates::FileProgress progress(files.size(), std::cerr);

  // Loop over all files in the input.
  for (const auto& path : files) {
    progress.tick();

    podio::ROOTReader reader;
    reader.openFile(path.string());
    const std::size_t total_events = reader.getEntries("events");

    // Per file, loop over all events.
    for (std::size_t event_index = 0; event_index < total_events; ++event_index) {
      auto data = reader.readEntry("events", event_index);
      if (!data) continue;

      podio::Frame frame(std::move(data));

      // Lock onto the first insert hit collection name and reuse it for later events.
      if (collection_name.empty()) {
        collection_name = rates::insert_analysis::find_insert_collection(frame);
      }
      if (collection_name.empty() || !rates::has_collection(frame, collection_name)) continue;

      const auto& hits = frame.get<edm4hep::SimCalorimeterHitCollection>(collection_name);

      // Loop over all hits in this insert collection.
      for (const auto& hit : hits) {
        const std::uint64_t cell_id = static_cast<std::uint64_t>(hit.getCellID());
        const auto cell = decoder.cell(cell_id);
        if (cell.layer < 1 || cell.layer > 60) continue;
        hist.Fill(hit.getEnergy()); // Add this accepted insert hit to the global energy spectrum.
      }
    }
  }
  std::cerr << "\n";

  if (collection_name.empty()) {
    std::cerr << "Failed to find an insert hit collection\n";
    return 1;
  }
  if (hist.GetEntries() == 0) {
    std::cerr << "No insert hits found in " << args.input_dir << "\n";
    return 1;
  }

  // Write the histogram and its canvas once the full sample has been processed.
  TFile output(args.output_file.c_str(), "RECREATE");
  if (!output.IsOpen()) {
    std::cerr << "Failed to open output " << args.output_file << "\n";
    return 1;
  }

  hist.Write();
  TCanvas canvas("c_hit_energy", hist.GetTitle(), 1000, 800);
  canvas.SetLogy();
  hist.Draw("hist");
  canvas.Write();

  output.Close();

  return 0;
}
