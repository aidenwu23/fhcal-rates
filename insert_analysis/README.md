# Physical insert analysis

Analysis for the updated ePIC insert: 47 mm square scintillator tiles on a
47.2 mm pitch, 60 physical layers, 54 right-side and 40 left-side tiles per layer.
The full 64-bit cell ID identifies a channel. Hit energies are summed per cell
within each event before thresholding. Transverse remapping, longitudinal
regrouping, inner-ring masks, and virtual chips are absent.

## Commands

Build through the parent `rates` CMake project. Use simulation files generated
with the updated tile geometry.

```bash
./build/insert_occupancy -i data/NEW_TILE_SAMPLE -o insert_plots/occupancy.root
./build/insert_plot_hits -i data/NEW_TILE_SAMPLE -o insert_plots/plot_hits.root
./build/insert_histogram_mip -i data/NEW_TILE_MUON_SAMPLE -o insert_plots/histogram_mip.root
./build/insert_bkg_composition -i data/NEW_TILE_SAMPLE -o insert_plots/bkg_composition.root
```

Occupancy and the MIP spectrum accept a ROOT file or directory; the other tools
accept directories, matching their original counterparts.

## Occupancy outputs

Products are under `physical_tiles/`:

- `channels`: tile cell ID, side, physical layer, column, row, world center,
  passing events, accepted hit multiplicity, hit rate, and payload data rate.
- `n_events`: accepted events, including empty events with the insert collection.
- `channel_hit_rate/` and `channel_data_rate/`: distributions and canvases for
  each physical layer and all layers together.
- `xy/`: occupancy and hit-rate maps by tile column and row, separated into
  `right` (side 0) and `left` (side 1), for each layer and the layer sum.
- `hits_per_event/`: thresholded hit multiplicity distributions and canvases.
- `channel_hit_rate_vs_mip/` and `channel_data_rate_vs_mip/`: p95/p99 scans.
- `side_data_rate_vs_mip/`: summed channel payload by detector side.

All 5,640 physical tile IDs are initialized, including tiles with zero hits.
Enumeration follows the current geometry: system 115, sensitive slice 5, and
`system:8,side:1,layer:8,slice:7,x:32:-16,y:-16`. Centers use the existing
`HcalEndcapPInsertCellIDDecoder::position_new` function. Geometry changes require
updating this enumeration and the shared center decoder.

The nominal selection is summed cell energy greater than 0.5 MIP. Scans cover
0.0–1.5 MIP in steps of 0.1. Retained assumptions are 0.0004 GeV/MIP,
2 microseconds/event, 32 bits/channel/sample, and 4 samples/event.
Each tile contributes one passing event per threshold, independent of hit
multiplicity. Data rates represent channel payload; chip framing overhead is
excluded. Percentiles include the full initialized tile population.

The MIP spectrum and background-composition executables retain the original
hit-level energy definitions. The hit-position tool plots decoded physical tile
centers in the first four layers, separated by side.
