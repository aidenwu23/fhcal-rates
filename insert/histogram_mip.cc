/*
./build/insert_histogram_mip -i data/muon_tiles.edm4hep.root -o plots/insert/histogram_mip.root
*/

#include <TFile.h>
#include <TH1D.h>

#include <edm4hep/SimCalorimeterHit.h>

#include "EventReader.h"
#include "Plotting.h"

#include <exception>
#include <iostream>

int main(int argc, char** argv) try {
  TH1::AddDirectory(false);
  const auto args = rates::parseArguments(argc, argv);
  TH1D hist("h_hit_energy", "Insert MIP response;hit energy [GeV];hits", 300, 0, 0.03);

  // Fill the MIP spectrum once per simulated hit.
  rates::forEachInsertHit(args.input, [&](const auto& hit) {
    hist.Fill(hit.getEnergy());
  });

  // Save the MIP spectrum on a logarithmic count axis.
  auto output = rates::createOutput(args.output);
  rates::save(output.get(), hist, true);
  return 0;
} catch (const std::exception& error) {
  std::cerr << error.what() << '\n';
  return 1;
}
