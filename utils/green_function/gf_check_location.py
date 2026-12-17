#!/usr/bin/env python
"""Where xgf3d puts a source, against where the solver put it.

The solver prints the element coordinates and the position of its source in
output_solver.txt; `xgf3d --seis` prints its own. They are the same element
and the same point when xi, eta, gamma and x, y, z agree. Under topography z
differs a little: the solver takes the surface elevation from nearby surface
points by inverse-distance weighting, xgf3d interpolates the elevation stored
with the element.

xi, eta, gamma also differ a little. With NGNOD = 8 the solver maps an element from its
corners; xgf3d always uses 27 of the stored points, whose coordinates are single
precision. A UTM northing of some 1e6 m is then rounded by up to 0.125 m (0.25 m
above 4.2e6 m), which is 1.5e-4 of the half width of a 1.7 km element.

Usage
-----
  gf_check_location.py LABEL=<xgf3d log>,<output_solver.txt> ... [--json out.json]
                       [--max-local X] [--max-z M]

Exit status 1 when a local coordinate differs by more than --max-local, or z
by more than --max-z metres.
"""

import argparse
import json
import re

from gf_compare import read_log

NUMBER = r"([-+0-9.EeDd]+)"


def read_solver(path):
    text = open(path).read()

    def grab(pattern, what):
        found = re.findall(pattern, text)
        if len(found) != 1:
            raise SystemExit(f"{path}: expected one line with the source's {what}, found {len(found)}")
        return found[0]

    local = [float(grab(rf"{c} coordinate of source in that element\s*:\s+{NUMBER}", c)) for c in ("xi", "eta", "gamma")]
    used = grab(r"position of the source that will be used:([\s\S]*?)error in location", "position")
    xyz = [float(re.search(rf"\b{c}:\s+{NUMBER}", used).group(1)) for c in "xyz"]
    return local, xyz


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("pairs", nargs="+", metavar="LABEL=LOG,OUTPUT_SOLVER")
    ap.add_argument("--json")
    ap.add_argument("--max-local", type=float)
    ap.add_argument("--max-z", type=float)
    args = ap.parse_args()

    out = {}
    print(f"{'source':10s} {'dx [m]':>10s} {'dy [m]':>10s} {'dz [m]':>10s} {'dxi':>10s} {'deta':>10s} {'dgamma':>10s}")
    for pair in args.pairs:
        label, _, files = pair.partition("=")
        log, solver = files.split(",")
        p = read_log(log)
        local, xyz = read_solver(solver)
        d = {"dx": p["source_x"] - xyz[0], "dy": p["source_y"] - xyz[1], "dz": p["source_z"] - xyz[2],
             "dxi": p["source_xi"] - local[0], "deta": p["source_eta"] - local[1],
             "dgamma": p["source_gamma"] - local[2]}
        out[label] = d
        print(f"{label:10s} " + " ".join(f"{d[k]:+10.3e}" for k in ("dx", "dy", "dz", "dxi", "deta", "dgamma")))

    if args.json:
        with open(args.json, "w") as f:
            json.dump(out, f, indent=2)

    bad = [k for k, d in out.items()
           if (args.max_local is not None and max(abs(d[c]) for c in ("dxi", "deta", "dgamma")) > args.max_local)
           or (args.max_z is not None and abs(d["dz"]) > args.max_z)]
    if bad:
        raise SystemExit(f"outside the limits: {' '.join(bad)}")


if __name__ == "__main__":
    main()
