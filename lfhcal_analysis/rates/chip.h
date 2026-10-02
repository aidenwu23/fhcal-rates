#pragma once

#include "core/shared.h"

#include <TDirectory.h>
#include <TH1D.h>

#include <cstdint>
#include <unordered_map>

namespace rates::lfhcal_analysis::chip {

struct ChipStats {
  // Full-sample occupancy, multiplicity, and payload totals for one chip.
  std::uint64_t passing_events = 0;
  std::uint64_t total_active_channels = 0;
  double total_payload_bits = 0.0;
};

struct ChipRateCounts {
  // Per-chip totals and event-level chip multiplicity histograms.
  std::unordered_map<rates::LFHCALChipID, ChipStats, rates::LFHCALChipIDHash> chips;
  TH1D* fired_chips_per_event = nullptr;
  TH1D* fired_channels_per_chip_event = nullptr;
};

void initialize_chip_rates(ChipRateCounts& chip_rates);
void fill_chip_rates(ChipRateCounts& chip_rates,
                      const EventChannels& passing_channels);
void write_chip_rates(TDirectory* parent, const ChipRateCounts& chip_rates, std::uint64_t n_events);

}  // namespace rates::lfhcal_analysis::chip
