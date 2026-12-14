#include "Plotting.h"

#include <TCanvas.h>
#include <TDirectory.h>
#include <TFile.h>
#include <TH1D.h>
#include <TROOT.h>

#include <algorithm>
#include <numeric>
#include <stdexcept>

namespace rates {

std::unique_ptr<TFile> createOutput(const std::filesystem::path& output) {
  if (output.has_parent_path()) std::filesystem::create_directories(output.parent_path());
  gROOT->SetBatch(true);
  TH1::AddDirectory(false);
  auto file = std::make_unique<TFile>(output.c_str(), "RECREATE");
  if (file->IsZombie()) throw std::runtime_error("Cannot create " + output.string());
  return file;
}

void save(TDirectory* directory, TH1& histogram, bool logY) {

  // Write the histogram to the hists subdirectory when present.
  auto* hists = directory->GetDirectory("hists");
  (hists ? hists : directory)->cd();
  histogram.SetStats(false);
  histogram.Write();

  // Draw and save the canvas in the plot directory.
  directory->cd();
  const auto name = "c_" + std::string(histogram.GetName() + 2);
  TCanvas canvas(name.c_str(), histogram.GetTitle(), 1000, 800);
  if (logY && histogram.GetMaximum() > 0) canvas.SetLogy();
  histogram.Draw(histogram.GetDimension() == 2 ? "colz" : "hist");
  canvas.Write();
}

void distribution(TDirectory* directory, const std::string& name, const std::string& title,
                  const std::vector<double>& values, bool logY) {
  const double peak = values.empty() ? 0 : *std::max_element(values.begin(), values.end());
  TH1D histogram(("h_" + name).c_str(), title.c_str(), 240, 0, peak > 0 ? 1.05 * peak : 1);

  // Loop over the measured values.
  for (double value : values) histogram.Fill(value);
  save(directory, histogram, logY);
}

Summary summarize(std::vector<double> values) {
  if (values.empty()) return {};

  // Use the sorted value at index floor(p * (N - 1)) for each percentile.
  std::sort(values.begin(), values.end());
  const auto last = values.size() - 1;
  return {std::accumulate(values.begin(), values.end(), 0.0) / values.size(),
          values[95 * last / 100], values[99 * last / 100]};
}

}  // namespace rates
