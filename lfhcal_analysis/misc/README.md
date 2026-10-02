# Source scatter

```sh
./build/lfhcal_source_scatter -i data/bkg_july_minbias -o lfhcal_plots/source_scatter.root --max-files 10
```

`--max-files` limits the input file count; omitting it processes all input files.

Writes a ROOT graph per source and a combined scatter canvas in the ROOT
file. Each point represents one event and one source family: x is simulated
hit count, y is summed deposited contribution energy in GeV. The x axis is
linear and the y axis is logarithmic; empty event-family pairs are omitted.

Passive hits are excluded. Channel grouping and MIP thresholds are absent.
Source assignment uses the shared generator-status classification. A hit counts
once for each family with a positive-energy contribution, so mixed-source hits
can appear in multiple families; their energy is split by contribution. Hits
without positive-energy contributions are excluded from source attribution.
