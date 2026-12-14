# FHCal Rate study

Code for estimating hit occupancy and readout rates in the ePIC LFHCal and forward calorimeter insert from EICrecon CALOROC hits.

## Build

Inside eic-shell, run

```bash
./build.sh
```

## Run

The main programs take a ROOT file or a directory of ROOT files containing `LFHCALCALOROCHits` or `HcalEndcapPInsertCALOROCHits`, respectively. Use the same ePIC geometry as the simulation, with eight LFHCal readout layers and a square-tile insert.

```bash
./build/lfhcal_main -i data/caloroc -o plots/lfhcal/occupancy.root
./build/insert_main -i data/caloroc -o plots/insert/occupancy.root
```

The output ROOT files contain occupancy, hit-rate, and data-rate plots. See [lfhcal/](lfhcal/README.md) and [insert/](insert/README.md) for details.

Legacy analyses live under `archive/` and build executables with an `old_` prefix.

Each event represents 2 us of simulated time. Hit rates count every CALOROC hit, including repeated hits on the same channel. Occupancy counts each active channel once per event. Both analyses assume 32 bits per stored 1A sample. LFHCal adds 128 bits per occupied sampling tick on each chip.

Save the Rucio dataset list for the matching geometry as `data/metadata/bkg.txt`, then run

```bash
python3 scripts/data_prep/run_reco_bkg.py 0 9 -o data/caloroc --list data/metadata/bkg.txt
```

The indices select an inclusive, zero-based range from the list. This step requires Rucio and EICrecon with FHCal digitization (`feat/lfhcal-integration`).
