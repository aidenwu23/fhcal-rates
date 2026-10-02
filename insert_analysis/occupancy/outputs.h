#pragma once

#include "decode_cell_id.h"

#include <TFile.h>
#include <edm4hep/SimCalorimeterHitCollection.h>

#include <array>
#include <cstdint>
#include <unordered_map>

namespace rates::insert_analysis {
constexpr int kNLayers = 60;
constexpr double kEventWindowSec = 2e-6;
constexpr double kTileMipGeV = 4e-4;
constexpr double kBitsPerHit = 32.0;
constexpr double kSamplesPerEvent = 4.0;
constexpr double kChannelPayloadBits = kBitsPerHit * kSamplesPerEvent;
constexpr std::size_t kNominalThresholdIndex = 5;
constexpr std::array<double, 16> kCoefficients = {0.0, 0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 1.0, 1.1, 1.2, 1.3, 1.4, 1.5};

struct ChannelStats {
  rates::HcalEndcapPInsertCellID cell;
  double x_mm = 0.0;
  double y_mm = 0.0;
  std::uint64_t total_hits = 0;
  std::array<std::uint64_t, kCoefficients.size()> pass_counts{};
};

struct Outputs {
  Outputs();
  std::unordered_map<std::uint64_t, ChannelStats> channels;
  std::array<std::unordered_map<int, std::uint64_t>, kNLayers + 1> hits_per_event;
};

void accumulate_event(Outputs& outputs,
                      const edm4hep::SimCalorimeterHitCollection& hits,
                      const rates::HcalEndcapPInsertCellIDDecoder& decoder);
void write_output(TFile& output, const Outputs& outputs, std::uint64_t n_events);
}  // namespace rates::insert_analysis
