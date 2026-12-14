#pragma once

#include <filesystem>
#include <stdexcept>
#include <string>
#include <string_view>

namespace rates {

struct Arguments {
  std::filesystem::path input;
  std::filesystem::path output;
};

inline Arguments parseArguments(int argc, char** argv) {
  Arguments args;

  // Loop over command-line options.
  for (int i = 1; i < argc; ++i) {
    const std::string_view option(argv[i]);

    if ((option == "-i" || option == "--input") && i + 1 < argc) {
      args.input = argv[++i];
    } else if ((option == "-o" || option == "--output") && i + 1 < argc) {
      args.output = argv[++i];
    } else {
      throw std::invalid_argument("Unexpected argument " + std::string(option));
    }
  }

  if (args.input.empty() || args.output.empty()) {
    throw std::invalid_argument(std::string("Usage: ") + argv[0] + " -i INPUT.root|DIR -o OUTPUT.root");
  }

  return args;
}

}  // namespace rates
