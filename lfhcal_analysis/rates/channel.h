#pragma once

#include "core/shared.h"

#include <TDirectory.h>

#include <array>
#include <cstdint>

namespace rates::lfhcal_analysis::channel {

void initialize_channel_rates(std::array<TH1D*, kNChannelTypes>& fired_channels_per_event);
void fill_channel_rates(std::array<LayerChannelRates, kNReadoutLayers + 1>& channel_rates_by_layer,
                        std::array<TH1D*, kNChannelTypes>& fired_channels_per_event,
                        const EventChannels& passing_channels);
void write_channel_rates(TDirectory* parent,
                  const std::array<LayerChannelRates, kNReadoutLayers + 1>& channel_rates_by_layer,
                  const std::array<TH1D*, kNChannelTypes>& fired_channels_per_event,
                  std::uint64_t n_events);

}  // namespace rates::lfhcal_analysis::channel
