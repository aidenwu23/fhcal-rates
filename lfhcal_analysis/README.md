# LFHCAL hit-rate and data-rate analysis

`run_all.sh` runs the built event-reading executable, then writes the
threshold summary table from its ROOT graphs. It expects the executable at
`build/lfhcal_rates` after the repository build.

```sh
./build.sh
```

```sh
./lfhcal_analysis/run_all.sh
```

The default input is `data/bkg_july_minbias`, and the default output directory is
`lfhcal_plots`. Both paths can be supplied as arguments.

The event reader constructs one collection of summed readout channels per event.
The eight readout layers use `5,5,5,5,10,10,10,10` tiles per channel, with
MIP energies of 3.5 MeV for 5-tile channels and 7.0 MeV for 10-tile channels.
`core/rate_outputs.cc` sends those channels to separate channel, chip, threshold,
spatial, radial, and central-rate accumulators. Each accumulator writes its own
ROOT directory inside `occupancy.root`. The table is written to
`tables/lfhcal.csv` beside that ROOT file. `rate_summary.csv` contains
source-separated channel-rate percentiles.
Channel and chip data-rate plots use Mb/s; the detector-total plot uses Gb/s.

Legacy analysis is retained in `old_analysis/lfhcal_analysis/`, with `old_`-prefixed executables.
