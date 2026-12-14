#!/usr/bin/env python3
"""

python3 scripts/overlay.py \
    -a plots/lfhcal/performance/energy_res_no_bkg.root -b plots/lfhcal/performance/energy_res.root \
    --label-a 'no-bkg' --label-b 'bkg' \
    -o plots/lfhcal/performance/energy_res_overlay.root

"""

import argparse
from pathlib import Path

import ROOT


ROOT.gROOT.SetBatch(True)


def parse_args():
    parser = argparse.ArgumentParser(
        description="Overlay matching canvases from two ROOT files."
    )
    parser.add_argument("-a", "--input-a", required=True, help="First ROOT file")
    parser.add_argument("-b", "--input-b", required=True, help="Second ROOT file")
    parser.add_argument("-o", "--output", required=True, help="Output ROOT file")
    parser.add_argument("--label-a", default="A", help="Legend label for first file")
    parser.add_argument("--label-b", default="B", help="Legend label for second file")
    return parser.parse_args()


def collect_canvases(directory, prefix=""):
    canvases = {}

    # Loop over ROOT objects in this directory.
    for key in directory.GetListOfKeys():
        name = key.GetName()
        obj = key.ReadObj()
        path = f"{prefix}/{name}" if prefix else name

        # Collect canvases by path.
        if obj.InheritsFrom("TDirectory"):
            canvases.update(collect_canvases(obj, path))
        elif obj.InheritsFrom("TCanvas"):
            canvases[path] = obj
    return canvases


def first_plot(canvas):

    # Loop over canvas objects and copy the first histogram or graph.
    for obj in canvas.GetListOfPrimitives():
        if obj.InheritsFrom("TH1") or obj.InheritsFrom("TGraph"):
            return obj.Clone()


def draw_overlay(path, canvas_a, canvas_b, out_file, label_a, label_b):
    plots = [
        (first_plot(canvas_a), ROOT.kBlue + 1, label_a),
        (first_plot(canvas_b), ROOT.kRed + 1, label_b),
    ]
    if not any(obj for obj, _, _ in plots):
        return

    out_canvas = ROOT.TCanvas(
        Path(path).name,
        canvas_a.GetTitle() or canvas_b.GetTitle(),
        1000,
        800,
    )

    # Use a logarithmic axis if either input uses one.
    out_canvas.SetLogx(canvas_a.GetLogx() or canvas_b.GetLogx())
    out_canvas.SetLogy(canvas_a.GetLogy() or canvas_b.GetLogy())
    out_canvas.SetLogz(canvas_a.GetLogz() or canvas_b.GetLogz())

    legend = ROOT.TLegend(0.68, 0.75, 0.88, 0.88)
    legend.SetBorderSize(1)

    first = True

    # Loop over the two input plots and draw them on shared axes.
    for obj, color, label in plots:
        if not obj:
            continue
        obj.SetLineColor(color)
        obj.SetMarkerColor(color)
        obj.SetMarkerStyle(20)
        obj.SetLineWidth(2)
        if obj.InheritsFrom("TH1"):
            obj.Draw("hist" if first else "hist same")
        else:
            obj.Draw("AP" if first else "P same")
        legend.AddEntry(obj, label, "l")
        first = False

    legend.Draw()
    directory = out_file

    # Loop over the original directory names to reproduce the output path.
    for part in Path(path).parent.parts:
        directory = directory.GetDirectory(part) or directory.mkdir(part)
    directory.cd()
    out_canvas.Write()
    out_file.cd()


def main():
    args = parse_args()

    input_a = ROOT.TFile.Open(args.input_a, "READ")
    input_b = ROOT.TFile.Open(args.input_b, "READ")
    if not input_a or input_a.IsZombie():
        raise SystemExit(f"Failed to open {args.input_a}")
    if not input_b or input_b.IsZombie():
        raise SystemExit(f"Failed to open {args.input_b}")

    output_path = Path(args.output)
    output_path.parent.mkdir(parents=True, exist_ok=True)
    output = ROOT.TFile(args.output, "RECREATE")
    if not output or output.IsZombie():
        raise SystemExit(f"Failed to open {args.output}")

    # Match canvases by path across both files.
    canvases_a = collect_canvases(input_a)
    canvases_b = collect_canvases(input_b)
    common_paths = sorted(set(canvases_a) & set(canvases_b))

    # Loop over matching canvases.
    for path in common_paths:
        draw_overlay(
            path,
            canvases_a[path],
            canvases_b[path],
            output,
            args.label_a,
            args.label_b,
        )

    output.Close()
    input_a.Close()
    input_b.Close()


if __name__ == "__main__":
    main()
