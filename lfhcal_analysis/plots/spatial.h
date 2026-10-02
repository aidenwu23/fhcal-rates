#pragma once

#include "core/shared.h"

#include <array>

namespace rates::lfhcal_analysis::spatial {

constexpr std::size_t kAllOrigins = rates::lfhcal_analysis::kNOriginFamilies;
constexpr std::size_t kNOriginGroups = kAllOrigins + 1;

struct SpatialRateCounts {
  // Nominal-threshold channel maps for every origin and the inclusive group.
  std::array<std::array<LayerChannelRates, kNReadoutLayers + 1>, kNOriginGroups> groups;
};

void fill_spatial_rates(SpatialRateCounts& spatial_rates,
                      const EventChannels& passing_channels);
void write_spatial_rates(TDirectory* parent, const SpatialRateCounts& spatial_rates, std::uint64_t n_events);

}  // namespace rates::lfhcal_analysis::spatial
