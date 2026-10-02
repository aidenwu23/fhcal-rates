#include "core/event_channels.h"

#include "classify_hit.h"

#include <edm4hep/MCParticle.h>

#include <cstdint>
#include <unordered_map>

namespace rates::lfhcal_analysis {

EventChannels build_event_channels(const edm4hep::SimCalorimeterHitCollection& hits,
                                   const rates::LFHCALCellIDDecoder& decoder) {
  std::unordered_map<rates::LFHCALChannelID, EventChannel, rates::LFHCALChannelIDHash> channels_by_id;

  // Loop over active hits and sum their energy by readout channel.
  for (const auto& hit : hits) {
    const auto cell_id = static_cast<std::uint64_t>(hit.getCellID());
    if (decoder.is_passive(cell_id)) continue;

    const auto channel_id = decoder.channel(cell_id);
    if (channel_id.rlayerz < 0 || channel_id.rlayerz >= kNReadoutLayers) continue;

    auto& channel = channels_by_id[channel_id];
    if (channel.hit_count == 0) {
      const auto position = decoder.position(cell_id);
      channel.channel = channel_id;
      channel.chip = decoder.decode_chip(cell_id);
      channel.x_mm = position.x_mm;
      channel.y_mm = position.y_mm;
    }
    channel.energy_gev += hit.getEnergy();
    ++channel.hit_count;

    // Loop over contributions to retain each channel's source energies.
    for (const auto& contribution : hit.getContributions()) {
      if (contribution.getEnergy() <= 0.0) continue;
      const int origin = rates::origin_index(contribution.getParticle().getGeneratorStatus());
      if (origin >= 0 && origin < static_cast<int>(channel.energy_by_origin.size())) {
        channel.energy_by_origin[origin] += contribution.getEnergy();
      }
    }
  }

  // Copy the completed channel signals into the event collection.
  EventChannels event_channels;
  event_channels.reserve(channels_by_id.size());
  // Loop over summed channels and append one signal per readout channel.
  for (const auto& [channel_id, channel] : channels_by_id) {
    (void)channel_id;
    event_channels.push_back(channel);
  }
  return event_channels;
}

}  // namespace rates::lfhcal_analysis
