#pragma once

#include "plots/central.h"
#include "plots/radius.h"
#include "plots/spatial.h"
#include "plots/threshold.h"
#include "rates/channel.h"
#include "rates/chip.h"
#include "reports/source_rate_summary.h"

#include <TFile.h>

#include <array>
#include <cstdint>

namespace rates::lfhcal_analysis {

struct RateOutputs {
  std::array<LayerChannelRates, kNReadoutLayers + 1> channel_rates_by_layer;
  // One fired-channel histogram for 5-tile channels and one for 10-tile channels.
  std::array<TH1D*, kNChannelTypes> fired_channels_per_event{};
  spatial::SpatialRateCounts spatial_rates;
  chip::ChipRateCounts chip_rates;
  central::CentralRateCounts central_channel_rates;
  std::array<threshold::ThresholdRateCounts, kMIPCoefficients.size()> threshold_rates;
  std::array<radius::RadialChipPayloads, radius::kThresholds.size()> radial_chip_rates;
  source_rate_summary::SourceRateCounts source_channel_rates;
};

void initialize_outputs(RateOutputs& outputs);
void fill_outputs(RateOutputs& outputs,
                      const EventChannels& event_channels);
void write_outputs(TFile& output,
                    const RateOutputs& outputs,
                    const rates::LFHCALCellIDDecoder& decoder,
                    std::uint64_t event_count);

}  // namespace rates::lfhcal_analysis
