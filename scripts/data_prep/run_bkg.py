#!/usr/bin/env python3

# python3 scripts/data_prep/run_bkg.py 0 9 -o data/bkg_july --list data/metadata/bkg_july.txt

import argparse
import subprocess
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]


def parse_args(output="data/bkg", dataset_list="data/metadata/bkg.txt"):
    parser = argparse.ArgumentParser()
    parser.add_argument("start", type=int, help="first dataset index (zero-based)")
    parser.add_argument("end", type=int, nargs="?", help="last dataset index (inclusive)")
    parser.add_argument("-o", dest="output", default=output)
    parser.add_argument("--list", default=dataset_list)
    parser.add_argument("--delete-intermediates", action="store_true")
    args = parser.parse_args()
    args.output = ROOT / args.output
    args.output.mkdir(parents=True, exist_ok=True)
    return args


def download(args):
    datasets = (ROOT / args.list).read_text().splitlines()
    end = args.start if args.end is None else args.end

    # Loop over datasets in the inclusive index range.
    for index, dataset in enumerate(datasets[args.start:end + 1], args.start):
        scope, name = dataset.split(":", 1)
        raw = ROOT / "data/raw" / scope / name.lstrip("/")
        result = subprocess.run(["rucio", "download", dataset, "--dir", "data/raw"],
                                cwd=ROOT, stdin=subprocess.DEVNULL)

        # Log missing files and continue with the next dataset.
        if result.returncode or not raw.exists():
            print(f"WARNING missing file at index {index}: {dataset}", flush=True)
            with (ROOT / "data/metadata/missing_files.txt").open("a") as log:
                log.write(f"{index}\t{dataset}\n")
            continue
        yield raw


def filter_hits(raw, output):
    subprocess.run([ROOT / "build/filter", "-i", raw, "-o", output], cwd=ROOT, check=True)


def main(args):

    # Loop over downloaded files and keep the detector and truth collections.
    for raw in download(args):
        filter_hits(raw, args.output / raw.name)

        # Remove the raw file after filtering when requested.
        if args.delete_intermediates:
            raw.unlink()


if __name__ == "__main__":
    main(parse_args())
