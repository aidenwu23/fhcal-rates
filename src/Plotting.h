#pragma once

#include "RateAnalysis.h"

#include <filesystem>
#include <memory>
#include <string>
#include <vector>

class TDirectory;
class TH1;
class TFile;

namespace rates {

void writePlots(const std::filesystem::path& output, const LFHCal& detector);
void writePlots(const std::filesystem::path& output, const Insert& detector);

std::unique_ptr<TFile> createOutput(const std::filesystem::path& output);
void save(TDirectory* directory, TH1& histogram, bool logY = false);
void distribution(TDirectory* directory, const std::string& name, const std::string& title,
                  const std::vector<double>& values, bool logY = false);

struct Summary {
  double mean = 0;
  double p95 = 0;
  double p99 = 0;
};

Summary summarize(std::vector<double> values);

}  // namespace rates
