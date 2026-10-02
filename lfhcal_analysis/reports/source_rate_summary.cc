#include "reports/source_rate_summary.h"

#include <algorithm>
#include <fstream>
#include <iomanip>
#include <stdexcept>
#include <vector>

namespace rates::lfhcal_analysis::source_rate_summary {
namespace {

double percentile_rate(const ChannelPassCounts& channel_passes,
                       double total_time_sec,
                       int percentile) {
  if (channel_passes.empty()) return 0.0;

  // Sort channel pass counts before selecting the requested percentile.
  std::vector<std::uint64_t> passes;
  passes.reserve(channel_passes.size());
  // Loop over channels and collect their pass counts.
  for (const auto& [channel_id, count] : channel_passes) {
    (void)channel_id;
    passes.push_back(count);
  }
  std::sort(passes.begin(), passes.end());
  const std::size_t index = static_cast<std::size_t>(percentile) * (passes.size() - 1) / 100;
  return static_cast<double>(passes[index]) / total_time_sec;
}

}  // namespace

void fill_source_rate_summary(SourceRateCounts& counts, const EventChannels& passing_channels) {
  // Loop over passing channels and count each source present in the channel.
  for (const auto& channel : passing_channels) {
    ++counts.channel_passes[0][channel.channel];
    if (channel.energy_by_origin[0] > 0.0) ++counts.channel_passes[1][channel.channel];
    if (channel.energy_by_origin[5] > 0.0) ++counts.channel_passes[2][channel.channel];
    // Loop over the remaining source families and count their group once.
    for (int origin : {1, 2, 3, 4, 6}) {
      if (channel.energy_by_origin[origin] > 0.0) {
        ++counts.channel_passes[3][channel.channel];
        break;
      }
    }
  }
}

void write_source_rate_summary(const std::filesystem::path& path,
               const SourceRateCounts& counts,
               std::uint64_t event_count) {
  // Write the p95 and p99 channel rates for every source group.
  std::ofstream csv(path);
  if (!csv) throw std::runtime_error("Failed to open rate summary CSV");
  csv << "metric,all_sources,DIS,pBeamGas,synrad_eBrem_eTouschek_eCoulomb_other\n";
  csv << std::setprecision(10);

  const double total_time_sec = static_cast<double>(event_count) * kEventWindowSec;
  // Loop over both percentiles and write one CSV row for each.
  for (int percentile : {95, 99}) {
    csv << "p" << percentile << "_channel_hz";
    // Loop over source groups in the column order from the header.
    for (const auto& channel_passes : counts.channel_passes) {
      csv << ',' << percentile_rate(channel_passes, total_time_sec, percentile);
    }
    csv << '\n';
  }
}

}  // namespace rates::lfhcal_analysis::source_rate_summary
