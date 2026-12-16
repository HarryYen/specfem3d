#!/usr/bin/env python
"""One overview figure and table from several gf_compare.py JSON files.

Each JSON is one source. The figure has three panels -- relative L2 (log
scale), amplitude ratio, and cross-correlation lag -- with the sources along
the horizontal axis, a colour per station and a marker per component, so the
whole validation is one picture: an STF width error stands out in the
amplitude, a timing error in the lag.

Usage
-----
  gf_summary.py --json case.json [case.json ...] [--png out.png] [--table out.md]
                [--threshold X] [--gate gate.json] [--location location.json]

`--threshold` draws the limit on the figure and reports against it; the exit
status is 1 only when `--gate` is also given and a gated component exceeds
it. That split is deliberate: in a workflow the figures are produced by one
rule and the pass/fail decision by a later one, so a failed gate removes only
its own gate file and never the figures needed to see why it failed.

`--location` appends the table of gf_check_location.py to the Markdown file.
"""

import argparse
import json
import math
from pathlib import Path

COMPONENTS = ("N", "E", "Z")
MARKERS = {"N": "o", "E": "s", "Z": "^"}


def load_rows(paths):
    """One row per source, station and component."""
    rows = []
    for path in paths:
        with open(path) as f:
            d = json.load(f)
        for station, r in d["stations"].items():
            for c in COMPONENTS:
                m = r[c]
                rows.append({"case": d["label"], "station": station, "comp": c,
                             "distance_km": r["plan"]["distance_km"],
                             **{k: m[k] for k in ("rel_l2", "amp_ratio", "lag_seconds", "gated")}})
    return rows


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--json", nargs="+", required=True, help="gf_compare.py outputs, one per source")
    ap.add_argument("--png", help="the overview figure")
    ap.add_argument("--table", help="the numbers as a Markdown table")
    ap.add_argument("--title", default="", help="for the figure and the table")
    ap.add_argument("--threshold", type=float, help="the relative-L2 limit: drawn, and reported against")
    ap.add_argument("--gate", help="write the verdict here and exit 1 on failure")
    ap.add_argument("--location", help="gf_check_location.py JSON to append to the table")
    args = ap.parse_args()

    rows = load_rows(args.json)
    if args.png:
        draw(args, rows)
    if args.table:
        write_table(args, rows)

    gated = [r for r in rows if r["gated"]]
    # NaN compares false with the threshold: a misfit that is not finite fails here
    failing = [r for r in gated if not math.isfinite(r["rel_l2"])
               or (args.threshold is not None and r["rel_l2"] > args.threshold)]
    finite = [r["rel_l2"] for r in gated if math.isfinite(r["rel_l2"])]
    worst = max(finite) if len(finite) == len(gated) else math.nan
    print(f"{args.title}: worst relative L2 {worst:.3e} over {len(gated)} gated components "
          f"({len(rows) - len(gated)} more below the size limit)")
    for r in failing:
        print(f"  above the limit: {r['case']} {r['station']} {r['comp']}  {r['rel_l2']:.3e}")

    if args.gate:
        verdict = {"threshold": args.threshold, "worst_rel_l2": worst, "gated": len(gated),
                   "pass": not failing, "failing": failing}
        with open(args.gate, "w") as f:
            json.dump(verdict, f, indent=2)
        if failing:
            raise SystemExit(1)


def draw(args, rows):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.lines import Line2D

    cases = list(dict.fromkeys(r["case"] for r in rows))
    stations = sorted({r["station"] for r in rows})
    colours = dict(zip(stations, plt.rcParams["axes.prop_cycle"].by_key()["color"]))
    n = len(stations) * len(COMPONENTS)

    fig, axes = plt.subplots(3, 1, figsize=(max(7, 1.1 * len(cases) + 2), 9), sharex=True)
    panels = (("rel_l2", "relative L2 misfit", True), ("amp_ratio", "amplitude ratio", False),
              ("lag_seconds", "cross-correlation lag [s]", False))
    for ax, (key, title, log) in zip(axes, panels):
        for r in rows:
            k = stations.index(r["station"]) * len(COMPONENTS) + COMPONENTS.index(r["comp"])
            x = cases.index(r["case"]) + 0.8 * ((k + 0.5) / n - 0.5)
            ax.scatter(x, r[key], marker=MARKERS[r["comp"]], s=34, linewidth=0.8, edgecolor=colours[r["station"]],
                       color=colours[r["station"]] if r["gated"] else "none")
        if log:
            ax.set_yscale("log")
            if args.threshold is not None:
                ax.axhline(args.threshold, color="r", lw=0.8, ls="--")
        else:
            ax.axhline(1.0 if key == "amp_ratio" else 0.0, color="0.5", lw=0.6)
        ax.set_title(title, fontsize=9, loc="left")
        ax.grid(True, axis="y", alpha=0.3)
    handles = [Line2D([], [], ls="", marker="o", color=colours[s], label=s) for s in stations]
    handles += [Line2D([], [], ls="", marker=MARKERS[c], color="0.4", label=c) for c in COMPONENTS]
    if any(not r["gated"] for r in rows):
        handles.append(Line2D([], [], ls="", marker="o", mfc="none", color="0.4", label="too small to gate"))
    if args.threshold is not None:
        handles.append(Line2D([], [], color="r", lw=0.8, ls="--", label=f"limit {args.threshold:.0e}"))
    fig.legend(handles=handles, fontsize=8, ncol=len(handles), loc="lower center")
    axes[-1].set_xticks(range(len(cases)))
    axes[-1].set_xticklabels(cases, fontsize=8)
    fig.suptitle(f"extracted against forward seismograms, {args.title}", fontsize=11)
    fig.tight_layout(rect=(0, 0.035, 1, 1))
    fig.savefig(args.png, dpi=130)
    plt.close(fig)


def write_table(args, rows):
    lines = [f"# {args.title}", "", "Extracted seismograms against forward runs (gf_compare.py).", "",
             "| source | station | distance [km] | component | relative L2 | amplitude ratio | lag [s] | gated |",
             "|---|---|---|---|---|---|---|---|"]
    for r in rows:
        lines.append(f"| {r['case']} | {r['station']} | {r['distance_km']:.1f} | {r['comp']} | {r['rel_l2']:.2e} | "
                     f"{r['amp_ratio']:.5f} | {r['lag_seconds']:+.4f} | {'yes' if r['gated'] else 'no'} |")
    if args.location:
        with open(args.location) as f:
            loc = json.load(f)
        lines += ["", "Source position, xgf3d minus solver (gf_check_location.py).", "",
                  "| source | x [m] | y [m] | z [m] | xi | eta | gamma |", "|---|---|---|---|---|---|---|"]
        for label, d in loc.items():
            lines.append(f"| {label} | {d['dx']:+.4f} | {d['dy']:+.4f} | {d['dz']:+.4f} | "
                         f"{d['dxi']:+.1e} | {d['deta']:+.1e} | {d['dgamma']:+.1e} |")
    Path(args.table).write_text("\n".join(lines) + "\n")


if __name__ == "__main__":
    main()
