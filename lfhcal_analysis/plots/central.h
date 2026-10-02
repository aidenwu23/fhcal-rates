#pragma once

#include "core/shared.h"

#include <TDirectory.h>

#include <array>
#include <cstdint>
#include <unordered_map>

namespace rates::lfhcal_analysis::central {

using ChannelPassMap = std::unordered_map<rates::LFHCALChannelID, std::uint64_t, rates::LFHCALChannelIDHash>;

struct CentralRateCounts {
  // Inclusive and origin-separated channel passes inside the central radius cut.
  std::array<ChannelPassMap, kMIPCoefficients.size()> all_passes;
  std::array<std::array<ChannelPassMap, kMIPCoefficients.size()>, 2> origin_passes;
};

void fill_central_channel_rates(CentralRateCounts& central_rates, const EventChannels& event_channels);
void write_central_channel_rates(TDirectory* parent, const CentralRateCounts& central_rates, std::uint64_t n_events);

}  // namespace rates::lfhcal_analysis::central
