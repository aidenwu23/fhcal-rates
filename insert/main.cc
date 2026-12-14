/*
./build/insert_main -i data/caloroc -o plots/insert/occupancy.root
*/

#include "EventReader.h"
#include "Plotting.h"

#include <exception>
#include <iostream>

int main(int argc, char** argv) try {
  const auto args = rates::parseArguments(argc, argv);

  // Count hits, stored samples and active frames per insert tile.
  const auto analysis = rates::readInsert(args.input);

  // Write tile rates, occupancy maps and the CSV summary.
  rates::writePlots(args.output, analysis);
  return 0;
} catch (const std::exception& error) {
  std::cerr << error.what() << '\n';
  return 1;
}
