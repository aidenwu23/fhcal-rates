#!/usr/bin/env python3

# python3 scripts/data_prep/run_reco_bkg.py 0 1 -o data/caloroc --list data/metadata/bkg_july_minbias.txt

import subprocess

from run_bkg import ROOT, download, filter_hits, parse_args


def main():
    args = parse_args("data/reco")
    filtered_dir = ROOT / "data/filtered"
    filtered_dir.mkdir(parents=True, exist_ok=True)

    # Loop over downloaded simulation files.
    for raw in download(args):
        tag = raw.name.removesuffix(".edm4hep.root").split(".")[-1]
        filtered = filtered_dir / f"lfhcal_{tag}.root"
        reco = args.output / f"caloroc_fhcal_{tag}.root"

        # Keep the detector and truth collections for reconstruction.
        filter_hits(raw, filtered)

        # Run EICrecon and save the event header and both CALOROC hit collections.
        subprocess.run([
            "eicrecon",
            f"-Ppodio:output_file={reco}",
            "-Ppodio:output_collections=EventHeader,LFHCALCALOROCHits,HcalEndcapPInsertCALOROCHits",
            filtered,
        ], cwd=ROOT, check=True)

        # Remove intermediate files after reconstruction when requested.
        if args.delete_intermediates:
            raw.unlink()
            filtered.unlink()


if __name__ == "__main__":
    main()
