#!/usr/bin/env python3
"""
Writes the top interface (free surface) of the example mesh and the interfaces.dat
that uses it, on a 1 km grid in UTM coordinates (zone 11):

  flat : z = 0 everywhere
  topo : smooth ramp in x (maximum slope 5 %, +/- 1 km) plus a 500 m Gaussian bump
         (sigma 5 km) centered above GF location (d)

The bottom interface (interface1.dat) is the one of the meshfem3D simple_model example.

Usage: python make_interfaces.py {flat|topo} OUTPUT_DIR
"""
import math
import sys
from pathlib import Path

X0, Y0, DX, NX, NY = 316000.0, 3655000.0, 1000.0, 102, 121   # covers the mesh (322.7-417.0 km, 3664.0-3773.6 km)
XC = 369840.19                                               # mesh center in x
XB, YB = 393610.95495972, 3746119.24714755                   # GF location (d): 33.85 N, 118.15 W


def z_top(x, y, variant):
    if variant == "flat":
        return 0.0
    ramp = 1000.0 * math.tanh((x - XC) / 20000.0)
    bump = 500.0 * math.exp(-((x - XB) ** 2 + (y - YB) ** 2) / (2.0 * 5000.0 ** 2))
    return ramp + bump


def main():
    if len(sys.argv) != 3 or sys.argv[1] not in ("flat", "topo"):
        sys.exit(__doc__)
    variant, out = sys.argv[1], Path(sys.argv[2])
    out.mkdir(parents=True, exist_ok=True)
    with open(out / "interface_top.dat", "w") as f:
        for j in range(NY):              # x varies fastest
            for i in range(NX):
                f.write(f"{z_top(X0 + i * DX, Y0 + j * DX, variant):.3f}\n")
    with open(out / "interfaces.dat", "w") as f:
        f.write("# number of interfaces\n 2\n")
        f.write("# interface 1 (simple_model): SUPPRESS_UTM_PROJECTION NXI NETA LONG_MIN LAT_MIN SPACING_XI SPACING_ETA\n")
        f.write(" .true.                    161  144  316000.d0  3655000.d0 20000.d0    20000.d0\n interface1.dat\n")
        f.write(f"# interface 2 (top, {variant}), given in UTM coordinates\n")
        f.write(f" .true.  {NX}  {NY}  {X0:.1f}d0  {Y0:.1f}d0  {DX:.1f}d0  {DX:.1f}d0\n interface_top.dat\n")
        f.write("# number of spectral elements in the vertical direction for each layer\n 11\n 4\n")


if __name__ == "__main__":
    main()
