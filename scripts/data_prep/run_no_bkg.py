#!/usr/bin/env python3

# python3 scripts/data_prep/run_no_bkg.py 0 99 -o data/reco_no_bkg_apr

from run_bkg import main, parse_args

if __name__ == "__main__":

    # Filter the no-background sample using the same detector selection.
    main(parse_args("data/reco_no_bkg", "data/metadata/no_bkg_apr.txt"))
