#pragma once

#include <cstdint>

namespace rates {

using CellID = std::uint64_t;

// LFHCALHits: system:8,moduleIDx:6,moduleIDy:6,moduletype:1,passive:1,
//             towerx:2,towery:1,rlayerz:4,layerz:4
namespace lfhcal {
constexpr int layers = 8;
constexpr bool passive(CellID cell) { return (cell >> 21) & 1; }
constexpr int layer(CellID cell) { return (cell >> 25) & 0xf; }
constexpr int group(CellID cell) { return layer(cell) < 4 ? 0 : 1; }

// Pulsecombiner keeps the first contributing tile's layerz, which can vary
// between events. Clearing layerz keeps the readout channel ID consistent.
constexpr CellID channel(CellID cell) { return cell & ~(0xfULL << 29); }

// One chip covers a 2x2 tower block across all readout layers. Keep the
// upper towerx bit to distinguish the two blocks of an 8M module.
constexpr CellID oppositeTowerMask = (1ULL << 22) | (1ULL << 24);
constexpr CellID chip(CellID cell) {
  return channel(cell) & ~((0xfULL << 25) | oppositeTowerMask);
}
}  // namespace lfhcal

// HcalEndcapPInsertHits: system:8,side:1,layer:8,slice:7,x:32:-16,y:-16
namespace insert {
constexpr int layers = 60;
constexpr int rows = 12;
constexpr int columns[2][rows] = {
    {8, 8, 4, 3, 2, 2, 2, 2, 3, 4, 8, 8},   // right
    {4, 4, 4, 3, 3, 2, 2, 3, 3, 4, 4, 4}};  // left

struct Tile {
  int side;
  int layer;
  int column;
  int row;
};

// Read the side, layer, column and row from a square tile ID.
constexpr Tile decode(CellID cell) {
  return {int((cell >> 8) & 1), int((cell >> 9) & 0xff),
          int((cell >> 32) & 0xffff), int(cell >> 48)};
}

// Build the cell ID for system 115 and sensitive slice 5.
constexpr CellID id(CellID side, CellID layer, CellID column, CellID row) {
  return 115ULL | (side << 8) | (layer << 9) | (5ULL << 17) | (column << 32) | (row << 48);
}
}  // namespace insert

}  // namespace rates
