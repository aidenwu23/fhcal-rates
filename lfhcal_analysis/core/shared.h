#pragma once

#include <TDirectory.h>
#include <TH1.h>
#include <TH1D.h>

#include "decode_cell_id.h"
#include "core/event_channel.h"
#include "utils.h"

#include <array>
#include <cstddef>
#include <cstdint>
#include <string>
#include <unordered_map>
#include <vector>

namespace rates::lfhcal_analysis {

// Readout layers contain 5,5,5,5,10,10,10,10 tiles per channel.
constexpr int kNReadoutLayers = 8;
constexpr int kNFiveTileLayers = 4;
constexpr int kAllLayers = kNReadoutLayers;
constexpr int kNChannelTypes = 2;
constexpr double kEventWindowSec = 2e-6;
constexpr double kNominalThresholdMIP = 0.1;
constexpr double kOverheadBits = 128.0;
constexpr double kBitsPerHit = 32.0;
constexpr double kSamplesPerEvent = 4.0;
constexpr std::array<double, 16> kMIPCoefficients = {
    0.0, 0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7,
    0.8, 0.9, 1.0, 1.1, 1.2, 1.3, 1.4, 1.5};

struct ChannelStats {
  // Full-sample position and nominal-threshold totals for one channel.
  double x_mm = 0.0;
  double y_mm = 0.0;
  std::uint64_t passing_events = 0;
};

struct LayerChannelRates {
  // Per-channel totals for one layer group.
  std::unordered_map<rates::LFHCALChannelID, ChannelStats, rates::LFHCALChannelIDHash> channels;
};

using EventChannels = std::vector<EventChannel>;

std::string layer_name(int layer);
std::string layer_title(int layer);
int channel_type(int layer);
double channel_mip_energy_gev(int layer);
std::string channel_type_name(int type);
std::string channel_type_title(int type);
std::size_t percentile_index(std::size_t n_values, double percentile);
void draw_and_write(TDirectory* directory, TH1* histogram, const char* canvas_name, bool logx = false, bool logy = false);

}  // namespace rates::lfhcal_analysis
