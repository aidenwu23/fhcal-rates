#include "RateAnalysis.h"

#include <edm4eic/RawCALOROCHitCollection.h>

#include <cstddef>
#include <stdexcept>
#include <unordered_set>

namespace rates {

void LFHCal::process(const edm4eic::RawCALOROCHitCollection& CALOROCHits) {
  ++events;
  std::unordered_set<CellID> activeChannels;

  struct ChipEvent {
    unsigned hits = 0;
    std::uint64_t samples = 0;
    std::unordered_set<std::int64_t> occupiedTicks;
  };
  std::unordered_map<CellID, ChipEvent> activeChips;

  // Loop over LFHCal CALOROC hits.
  for (const auto& CALOROCHit : CALOROCHits) {
    const auto cell = CALOROCHit.getCellID();
    if (lfhcal::passive(cell)) continue;

    if (lfhcal::layer(cell) >= lfhcal::layers) throw std::out_of_range("LFHCal readout layer");

    // Accumulate hits and samples per channel.
    const auto samples = CALOROCHit.getASamples().size();
    const auto id = lfhcal::channel(cell);
    auto& channel = channels[id];
    ++channel.hits;
    channel.samples += samples;
    activeChannels.insert(id);

    // Count every sample toward the chip payload.
    auto& chip = activeChips[lfhcal::chip(cell)];
    ++chip.hits;
    chip.samples += samples;

    // Count each occupied timestamp tick (once at most) for overhead.
    const std::int64_t firstTick = CALOROCHit.getTimeStamp();

    for (std::size_t i = 0; i < samples; ++i) {
      chip.occupiedTicks.insert(firstTick + static_cast<std::int64_t>(i));
    }
  }

  std::array<unsigned, 2> fired{};

  // Loop over active channels to update occupancy.
  for (const auto id : activeChannels) {
    ++channels[id].activeEvents;
    ++fired[lfhcal::group(id)];
  }

  // Loop over the 5-sum and 10-sum groups to record channel multiplicities.
  for (int i = 0; i < 2; ++i) ++channelsPerEvent[i][fired[i]];

  // Accumulate payload and occupied ticks separately for each chip.
  for (const auto& [id, event] : activeChips) {
    auto& chip = chips[id];
    ++chip.activeEvents;
    chip.samples += event.samples;
    chip.activeTicks += event.occupiedTicks.size();
    ++hitsPerActiveChip[event.hits];
  }
  ++chipsPerEvent[activeChips.size()];
}

Insert::Insert() {

  // Loop over both insert sides.
  for (int side = 0; side < 2; ++side) {

    // Loop over physical layers.
    for (int layer = 1; layer <= insert::layers; ++layer) {

      // Loop over tile rows.
      for (int row = 0; row < insert::rows; ++row) {

        // Loop over the columns present in this row.
        for (int column = 0; column < insert::columns[side][row]; ++column) {
          tiles.try_emplace(insert::id(side, layer, column, row));
        }
      }
    }
  }
}

void Insert::process(const edm4eic::RawCALOROCHitCollection& CALOROCHits) {
  ++events;
  std::unordered_set<CellID> activeTiles;

  // Loop over insert CALOROC hits.
  for (const auto& CALOROCHit : CALOROCHits) {
    const auto id = CALOROCHit.getCellID();
    auto& tile = tiles.at(id);
    ++tile.hits;
    tile.samples += CALOROCHit.getASamples().size();
    activeTiles.insert(id);
  }

  // Loop over active tiles to update occupancy.
  for (const auto id : activeTiles) ++tiles.at(id).activeEvents;
}

}  // namespace rates
