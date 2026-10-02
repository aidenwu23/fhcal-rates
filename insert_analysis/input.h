#pragma once

#include "utils.h"

#include <podio/Frame.h>

#include <cstdlib>
#include <filesystem>
#include <iostream>
#include <string>
#include <string_view>
#include <vector>

namespace rates::insert_analysis {
struct Args {
  std::string input_dir;
  std::string output_file;
};

inline void usage(const char* argv0) {
  std::cerr << "Usage: " << argv0 << " -i INPUT -o OUTPUT.root\n";
}

inline Args parse_args(int argc, char* argv[]) {
  Args args;
  for (int i = 1; i < argc; ++i) {
    const std::string_view arg(argv[i]);
    if ((arg == "-i" || arg == "--input") && i + 1 < argc) {
      args.input_dir = argv[++i];
    } else if ((arg == "-o" || arg == "--output") && i + 1 < argc) {
      args.output_file = argv[++i];
    } else {
      usage(argv[0]);
      std::exit(1);
    }
  }
  if (args.input_dir.empty() || args.output_file.empty()) {
    usage(argv[0]);
    std::exit(1);
  }
  return args;
}

inline std::string find_insert_collection(const podio::Frame& frame) {
  for (const auto& name : frame.getAvailableCollections()) {
    if (name.find("HcalEndcapPInsert") != std::string::npos &&
        name.find("Contributions") == std::string::npos) {
      return name;
    }
  }
  return "";
}

inline std::vector<std::filesystem::path> input_files(const std::string& input) {
  const std::filesystem::path path(input);
  if (std::filesystem::is_regular_file(path) && path.extension() == ".root") {
    return {path};
  }
  return rates::find_root_files(input);
}
}  // namespace rates::insert_analysis
