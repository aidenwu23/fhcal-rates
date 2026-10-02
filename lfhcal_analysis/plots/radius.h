#pragma once

#include "core/shared.h"

#include <TDirectory.h>

#include <array>
#include <cstdint>
#include <unordered_map>

namespace rates::lfhcal_analysis::radius {

constexpr std::array<double, 3> kThresholds = {0.1, 0.3, 0.5};

struct RadialChipPayloads {
  std::unordered_map<rates::LFHCALChipID, double, rates::LFHCALChipIDHash> payload_bits;
};

void fill_radial_chip_rates(std::array<RadialChipPayloads, kThresholds.size()>& radial_payloads,
                      const EventChannels& event_channels);
void write_radial_chip_rates(TDirectory* parent,
                  const std::array<RadialChipPayloads, kThresholds.size()>& radial_payloads,
                  const rates::LFHCALCellIDDecoder& decoder,
                  std::uint64_t n_events);

}  // namespace rates::lfhcal_analysis::radius
