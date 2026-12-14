/*
./build/lfhcal_main -i data/caloroc -o plots/lfhcal/occupancy.root
*/

#include "EventReader.h"
#include "Plotting.h"

#include <exception>
#include <iostream>

int main(int argc, char** argv) try {
  const auto args = rates::parseArguments(argc, argv);

  // Count LFHCal hits, active channels and active chips.
  const auto analysis = rates::readLFHCal(args.input);

  // Write occupancy maps, rates and the CSV summary.
  rates::writePlots(args.output, analysis);
  return 0;
} catch (const std::exception& error) {
  std::cerr << error.what() << '\n';
  return 1;
}
