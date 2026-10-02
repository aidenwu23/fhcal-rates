#pragma once

#include "core/shared.h"

#include <array>
#include <cstdint>
#include <filesystem>
#include <unordered_map>

namespace rates::lfhcal_analysis::source_rate_summary {

using ChannelPassCounts = std::unordered_map<rates::LFHCALChannelID, std::uint64_t, rates::LFHCALChannelIDHash>;

struct SourceRateCounts {
  // Channel pass counts for all sources, DIS, beam gas, and other backgrounds.
  std::array<ChannelPassCounts, 4> channel_passes;
};

void fill_source_rate_summary(SourceRateCounts& counts, const EventChannels& passing_channels);
void write_source_rate_summary(const std::filesystem::path& path,
               const SourceRateCounts& counts,
               std::uint64_t event_count);

}  // namespace rates::lfhcal_analysis::source_rate_summary
