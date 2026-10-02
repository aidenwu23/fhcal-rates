#!/usr/bin/env bash
set -euo pipefail

if [[ $# -gt 2 ]]; then
  echo "Usage: $0 [INPUT.root|DIR] [OUTPUT_DIR]" >&2
  exit 1
fi

script_dir="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
input_path="${1:-$script_dir/../data/bkg_july_minbias}"
output_dir="${2:-$script_dir/../lfhcal_plots}"
executable="$script_dir/../build/lfhcal_rates"

# Run the built rate executable and generate its table.
if [[ ! -x "$executable" ]]; then
  echo "Missing $executable; build the lfhcal_rates target first." >&2
  exit 1
fi
mkdir -p "$output_dir"
"$executable" -i "$input_path" -o "$output_dir/occupancy.root"
root -l -b -q "$script_dir/reports/print_occupancy_tables.C(\"$output_dir/occupancy.root\",\"$output_dir/tables\")"
