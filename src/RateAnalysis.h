#pragma once

#include "CellID.h"

#include <array>
#include <cstdint>
#include <map>
#include <unordered_map>

namespace edm4eic { class RawCALOROCHitCollection; }

namespace rates {

// Each event covers 2 microseconds. Each stored CALOROC 1A sample occupies 32 bits.
constexpr double eventSeconds = 2e-6;
constexpr unsigned sampleBits = 32;

// Two header words and two trailer words per occupied chip tick.
constexpr unsigned overheadBits = 128;

struct Channel {
  std::uint64_t hits = 0;
  std::uint64_t samples = 0;
  std::uint64_t activeEvents = 0;

  double bits() const { return sampleBits * double(samples); }
};

struct Chip {
  std::uint64_t activeEvents = 0;
  std::uint64_t activeTicks = 0;
  std::uint64_t samples = 0;

  double bits() const {
    const double totalOverheadBits = overheadBits * double(activeTicks);
    const double payloadBits = sampleBits * double(samples);
    return totalOverheadBits + payloadBits;
  }
};

using Multiplicity = std::map<unsigned, std::uint64_t>;

struct LFHCal {
  std::uint64_t events = 0;
  std::unordered_map<CellID, Channel> channels;
  std::unordered_map<CellID, Chip> chips;
  std::array<Multiplicity, 2> channelsPerEvent;
  Multiplicity chipsPerEvent;
  Multiplicity hitsPerActiveChip;

  void process(const edm4eic::RawCALOROCHitCollection& CALOROCHits);
};

struct Insert {
  std::uint64_t events = 0;
  std::map<CellID, Channel> tiles;

  Insert();
  void process(const edm4eic::RawCALOROCHitCollection& CALOROCHits);
};

}  // namespace rates
